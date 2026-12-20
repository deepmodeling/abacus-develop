#ifdef __LIBXC

#include "libxc_abacus.h"
#include "libxc_tb09.h"
#include "source_base/formatter.h"
#include "source_base/module_device/memory_op.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/charge.h"
#include "xc_functional.h"
#ifdef __EXX
#include "source_hamilt/module_xc/exx_info.h"
#endif

#include <xc.h>

#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <vector>

void XC_Functional_Libxc::xc_cuda_exc_vxc(
    xc_func_type &func,
    const int nrxx,
    const double *rho,
    const double *sigma,
    double *exc,
    double *vrho,
    double *vsigma)
{
    ModuleBase::timer::start("Libxc", "xc_cuda_exc_vxc");
#if defined(__CUDA) && defined(ABACUS_LIBXC_CUDA)
    if (nrxx > 0)
    {
        const bool is_lda = func.info->family == XC_FAMILY_LDA;
        const bool is_gga = func.info->family == XC_FAMILY_GGA || func.info->family == XC_FAMILY_HYB_GGA;
        if (!is_lda && !is_gga)
        {
            throw std::domain_error("Libxc CUDA evaluation supports LDA and GGA potentials only.");
        }
        // At most 5.5 MiB per rank for polarized GGA; Libxc's mix workspace
        // is also bounded by this batch size. No grid-sized cache is retained.
        const int capacity = std::min(nrxx, 65536);
        const int nspin = func.dim.rho;
        const int nsigma = func.dim.sigma;
        const std::size_t rho_count = static_cast<std::size_t>(capacity) * nspin;
        const std::size_t sigma_count = static_cast<std::size_t>(capacity) * nsigma;
        const std::size_t count = 2 * rho_count + 2 * sigma_count + capacity;
        double *buffer = nullptr;
        resmem_dd_op()(buffer, count);
        std::unique_ptr<double, delmem_dd_op> workspace(buffer);
        double *d_rho = buffer;
        double *d_sigma = d_rho + rho_count;
        double *d_exc = d_sigma + sigma_count;
        double *d_vrho = d_exc + capacity;
        double *d_vsigma = d_vrho + rho_count;
        for (int start = 0; start < nrxx;)
        {
            const int remaining = nrxx - start;
            const int points = std::min(capacity, remaining);
            const std::size_t rho_offset = static_cast<std::size_t>(start) * nspin;
            const std::size_t sigma_offset = static_cast<std::size_t>(start) * nsigma;
            const std::size_t nrho = static_cast<std::size_t>(points) * nspin;
            const std::size_t nsig = static_cast<std::size_t>(points) * nsigma;
            const double *rho_in = rho + rho_offset;
            double *exc_out = exc + start;
            double *vrho_out = vrho + rho_offset;
            syncmem_d2d_h2d_op()(d_rho, rho_in, nrho);
            if (is_lda)
            {
                xc_lda_exc_vxc(&func, points, d_rho, d_exc, d_vrho);
            }
            else
            {
                const double *sigma_in = sigma + sigma_offset;
                double *vsigma_out = vsigma + sigma_offset;
                syncmem_d2d_h2d_op()(d_sigma, sigma_in, nsig);
                xc_gga_exc_vxc(&func, points, d_rho, d_sigma, d_exc, d_vrho, d_vsigma);
                syncmem_d2d_d2h_op()(vsigma_out, d_vsigma, nsig);
            }
            // Blocking copies complete Libxc's default-stream kernels before
            // the host consumes derivatives or reuses the device workspace.
            syncmem_d2d_d2h_op()(exc_out, d_exc, points);
            syncmem_d2d_d2h_op()(vrho_out, d_vrho, nrho);
            start += points;
        }
    }
#else
    throw std::domain_error("Libxc CUDA evaluation is unavailable in this build.");
#endif
    ModuleBase::timer::end("Libxc", "xc_cuda_exc_vxc");
}

void XC_Functional_Libxc::gradcorr_ncgga_sf_libxc(
    const std::vector<int> &func_id,
    const std::size_t nrxx,
    const double tpiba,
    const Charge *const chr,
    const std::map<int, double> *scaling_factor,
    const double hybrid_alpha,
    const double hse_omega,
    std::vector<double> &stress_gga)
{
    constexpr int nspin = 2;
    stress_gga.assign(9, 0.0);

    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(func_id, XC_POLARIZED, hybrid_alpha, hse_omega);
    bool has_gga = false;
    for (const xc_func_type &func : funcs)
    {
        has_gga = has_gga || func.info->family == XC_FAMILY_GGA || func.info->family == XC_FAMILY_HYB_GGA;
    }
    if (!has_gga)
    {
        XC_Functional_Libxc::finish_func(funcs);
        return;
    }

    // This is the same forward graph used by v_xc_libxc: the local spin map,
    // FFT gradients of the mapped densities, and the sigma invariants are constructed
    // once and shared by all Libxc components.
    const XC_Functional_Libxc::NclSfDiscreteData sf_data =
        XC_Functional_Libxc::make_ncl_sf_discrete_data(nrxx, tpiba, chr, true);
    const std::vector<double> &rho = sf_data.rho;
    const std::vector<double> sigma = XC_Functional_Libxc::convert_sigma(sf_data.spin_gradient);
    std::vector<double> aggregate_dsigma(3 * nrxx, 0.0);

    for (xc_func_type &func : funcs)
    {
        if (func.info->family != XC_FAMILY_GGA && func.info->family != XC_FAMILY_HYB_GGA)
        {
            continue;
        }

        constexpr double rho_threshold = 1.0e-6;
        constexpr double grho_threshold = 1.0e-10;
        xc_func_set_dens_threshold(&func, rho_threshold);
        const std::vector<double> sgn =
            XC_Functional_Libxc::cal_sgn(rho_threshold, grho_threshold, func, nspin, nrxx, rho, sigma);
        std::vector<double> exc(nrxx);
        std::vector<double> vrho(nspin * nrxx);
        std::vector<double> vsigma(3 * nrxx);
        constexpr int nr_batch_size = 1024;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ir_start = 0; ir_start < static_cast<int>(nrxx); ir_start += nr_batch_size)
        {
            const int ir_end = std::min(ir_start + nr_batch_size, static_cast<int>(nrxx));
            const int nrxx_thread = ir_end - ir_start;
            xc_gga_exc_vxc(
                &func, nrxx_thread, rho.data() + ir_start * nspin, sigma.data() + ir_start * 3, exc.data() + ir_start,
                vrho.data() + ir_start * nspin, vsigma.data() + ir_start * 3);
        }

        double factor = 1.0;
        if (scaling_factor != nullptr)
        {
            const std::map<int, double>::const_iterator entry = scaling_factor->find(func.info->number);
            if (entry != scaling_factor->end())
            {
                factor = entry->second;
            }
        }
        const XC_Functional_Libxc::LibxcWeightedDerivatives weighted =
            XC_Functional_Libxc::make_libxc_weighted_derivatives(func, nspin, nrxx, sgn, rho, sigma, exc, vrho, vsigma);
        for (std::size_t index = 0; index < aggregate_dsigma.size(); ++index)
        {
            aggregate_dsigma[index] += factor * weighted.dsigma[index];
        }
    }

    // For g_s = G_h N_s(x), a reciprocal-metric variation at fixed real-grid
    // density values changes G_h while holding N_s(x) fixed. The gradient-metric
    // contribution is sum_s h_s,l g_s,m, with h_s = df/dg_s built from the
    // sanitizer-reversed, component-scaled aggregate above. This is only the
    // gradient-metric contribution, not the full cell-strain derivative.
#ifdef _OPENMP
#pragma omp parallel
    {
        std::vector<double> local_stress(9, 0.0);
#pragma omp for schedule(static, 512)
        for (std::size_t ir = 0; ir < nrxx; ++ir)
        {
            const std::size_t sigma_index = 3 * ir;
            const ModuleBase::Vector3<double> &grad_up = sf_data.spin_gradient[0][ir];
            const ModuleBase::Vector3<double> &grad_down = sf_data.spin_gradient[1][ir];
            const ModuleBase::Vector3<double> h_up =
                ModuleBase::e2 *
                (2.0 * aggregate_dsigma[sigma_index] * grad_up + aggregate_dsigma[sigma_index + 1] * grad_down);
            const ModuleBase::Vector3<double> h_down =
                ModuleBase::e2 *
                (2.0 * aggregate_dsigma[sigma_index + 2] * grad_down + aggregate_dsigma[sigma_index + 1] * grad_up);
            const double grad_up_component[3] = {grad_up.x, grad_up.y, grad_up.z};
            const double grad_down_component[3] = {grad_down.x, grad_down.y, grad_down.z};
            const double h_up_component[3] = {h_up.x, h_up.y, h_up.z};
            const double h_down_component[3] = {h_down.x, h_down.y, h_down.z};
            for (int l = 0; l < 3; ++l)
            {
                for (int m = 0; m <= l; ++m)
                {
                    local_stress[l * 3 + m] +=
                        h_up_component[l] * grad_up_component[m] + h_down_component[l] * grad_down_component[m];
                }
            }
        }
#pragma omp critical(libxc_ncgga_stress_reduce)
        {
            for (int l = 0; l < 3; ++l)
            {
                for (int m = 0; m <= l; ++m)
                {
                    stress_gga[l * 3 + m] += local_stress[l * 3 + m];
                }
            }
        }
    }
#else
    for (std::size_t ir = 0; ir < nrxx; ++ir)
    {
        const std::size_t sigma_index = 3 * ir;
        const ModuleBase::Vector3<double> &grad_up = sf_data.spin_gradient[0][ir];
        const ModuleBase::Vector3<double> &grad_down = sf_data.spin_gradient[1][ir];
        const ModuleBase::Vector3<double> h_up = ModuleBase::e2 * (2.0 * aggregate_dsigma[sigma_index] * grad_up +
                                                                      aggregate_dsigma[sigma_index + 1] * grad_down);
        const ModuleBase::Vector3<double> h_down =
            ModuleBase::e2 *
            (2.0 * aggregate_dsigma[sigma_index + 2] * grad_down + aggregate_dsigma[sigma_index + 1] * grad_up);
        const double grad_up_component[3] = {grad_up.x, grad_up.y, grad_up.z};
        const double grad_down_component[3] = {grad_down.x, grad_down.y, grad_down.z};
        const double h_up_component[3] = {h_up.x, h_up.y, h_up.z};
        const double h_down_component[3] = {h_down.x, h_down.y, h_down.z};
        for (int l = 0; l < 3; ++l)
        {
            for (int m = 0; m <= l; ++m)
            {
                stress_gga[l * 3 + m] +=
                    h_up_component[l] * grad_up_component[m] + h_down_component[l] * grad_down_component[m];
            }
        }
    }
#endif

    XC_Functional_Libxc::finish_func(funcs);
}

std::tuple<double, double, ModuleBase::matrix> XC_Functional_Libxc::v_xc_libxc( // Peize Lin update for nspin==4 at
                                                                                // 2023.01.14
    const std::vector<int>& func_id,
    const int& nrxx,     // number of real-space grid
    const double& omega, // volume of cell
    const double tpiba,
    const Charge* const chr,
    const int nspin_in,
    const bool domag,
    const bool domag_z,
    const int gga_grad,
    const std::map<int, double>* scaling_factor,
    const double hybrid_alpha,
    const double hse_omega)
{
    return v_xc_libxc(
        func_id, nrxx, omega, tpiba, chr, nspin_in, domag, domag_z, gga_grad, scaling_factor, hybrid_alpha, hse_omega,
        false);
}

std::tuple<double, double, ModuleBase::matrix> XC_Functional_Libxc::v_xc_libxc( // Peize Lin update for nspin==4 at
                                                                                // 2023.01.14
    const std::vector<int>& func_id,
    const int& nrxx,     // number of real-space grid
    const double& omega, // volume of cell
    const double tpiba,
    const Charge* const chr,
    const int nspin_in,
    const bool domag,
    const bool domag_z,
    const int gga_grad,
    const std::map<int, double>* scaling_factor,
    const double hybrid_alpha,
    const double hse_omega,
    const bool use_gpu)
{
    ModuleBase::TITLE("XC_Functional_Libxc", "v_xc_libxc");
    ModuleBase::timer::start("XC_Functional_Libxc", "v_xc_libxc");

    const int nspin = (nspin_in == 1 || (nspin_in == 4 && !domag && !domag_z)) ? 1 : 2;

    // For nspin=4 with noncollinear magnetism, gga_grad=2 selects the
    // regularized mapped-density local-collinear graph; gga_grad=0/1 keeps the
    // original collinear algorithm.
    const bool has_mag = domag || domag_z;
    const bool use_lca = (nspin_in == 4) && has_mag && gga_grad == 2;

    //----------------------------------------------------------
    // xc_func_type is defined in Libxc package
    // to understand the usage of xc_func_type,
    // use can check on website, for example:
    // https://www.tddft.org/programs/libxc/manual/libxc-5.1.x/
    //----------------------------------------------------------

    const int spin_mode = nspin == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(
        /* func_id = */ func_id,
        /* xc_polarized = */ spin_mode,
        /* hybrid_alpha = */ hybrid_alpha,
        /* hse_omega = */ hse_omega, use_gpu);

    const bool is_gga = [&funcs]()
    {
        for (xc_func_type &func : funcs)
        {
            switch (func.info->family)
            {
            case XC_FAMILY_GGA:
            case XC_FAMILY_HYB_GGA:
                return true;
            }
        }
        return false;
    }();

    // converting rho
    // For nspin=4, the charge density has 4 components:
    //   rho[0] = total charge, rho[1..3] = magnetization (mx, my, mz)
    // libxc works with spin-up/spin-down densities:
    //   rho_up = 0.5*(rho[0] + |m|), rho_dn = 0.5*(rho[0] - |m|)
    std::vector<double> rho;
    std::vector<double> amag;
    XC_Functional_Libxc::NclSfDiscreteData sf_data;
    if (1 == nspin || 2 == nspin_in)
    {
        rho = XC_Functional_Libxc::convert_rho(nspin, nrxx, chr);
    }
    else if (use_lca)
    {
        // gga_grad=2 uses one complete local map for both the Libxc density
        // input and the mapped-density FFT-gradient graph. LDA-only functionals
        // need the same local map but do not pay for gradients.
        sf_data = XC_Functional_Libxc::make_ncl_sf_discrete_data(nrxx, tpiba, chr, is_gga);
        rho = sf_data.rho;
    }
    else
    {
        std::tuple<std::vector<double>, std::vector<double>> rho_amag =
            XC_Functional_Libxc::convert_rho_amag_nspin4(nspin, nrxx, chr);
        rho = std::get<0>(std::move(rho_amag));
        amag = std::get<1>(std::move(rho_amag));
    }

    std::vector<std::vector<ModuleBase::Vector3<double>>> gdr;
    std::vector<double> sigma;
    if (is_gga)
    {
        if (use_lca)
        {
            gdr = sf_data.spin_gradient;
        }
        else
        {
            gdr = XC_Functional_Libxc::cal_gdr(nspin, nrxx, rho, tpiba, chr);
        }

        sigma = XC_Functional_Libxc::convert_sigma(gdr);
    }

    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(use_lca ? 4 : nspin, nrxx);
    XC_Functional_Libxc::LibxcWeightedDerivatives sf_weighted;
    if (use_lca)
    {
        sf_weighted.energy_sum = 0.0;
        sf_weighted.drho.assign(nrxx * nspin, 0.0);
        if (is_gga)
        {
            sf_weighted.dsigma.assign(nrxx * 3, 0.0);
        }
    }

    for (xc_func_type &func : funcs)
    {
        // thresholds: same convention as Quantum ESPRESSO's libxc interface
        // (XClib/xc_wrapper_gga.f90): exc and vrho are evaluated down to
        // rho_threshold_lda, while only the vsigma (gradient) term is
        // suppressed below rho_threshold_gga / grho_threshold_gga
        constexpr double rho_threshold_lda = 1E-10;
        constexpr double rho_threshold_gga = 1E-6;
        constexpr double grho_threshold_gga = 1E-10;

        // Keep the regularized mode's weighted-energy contract. The legacy
        // path uses upstream's separate density and gradient cutoffs.
        xc_func_set_dens_threshold(&func, use_lca ? rho_threshold_gga : rho_threshold_lda);

        // sgn for threshold masks
        const std::pair<std::vector<double>, std::vector<double>> sgn = XC_Functional_Libxc::cal_sgn_vxc(
            rho_threshold_lda, rho_threshold_gga, grho_threshold_gga, func, nspin, nrxx, rho, sigma);
        const std::vector<double> energy_mask =
            use_lca ? XC_Functional_Libxc::cal_sgn(rho_threshold_gga, grho_threshold_gga, func, nspin, nrxx, rho, sigma)
                    : sgn.first;

        std::vector<double> exc(nrxx);
        std::vector<double> vrho(nrxx * nspin);
        std::vector<double> vsigma(nrxx * ((1 == nspin) ? 1 : 3));

        ModuleBase::timer::start("Libxc", "xc_lda/gga_exc_vxc");
        if (use_gpu)
        {
            const double *rho_data = rho.data();
            const double *sigma_data = sigma.data();
            double *exc_data = exc.data();
            double *vrho_data = vrho.data();
            double *vsigma_data = vsigma.data();
            xc_cuda_exc_vxc(func, nrxx, rho_data, sigma_data, exc_data, vrho_data, vsigma_data);
        }
        else
        {
            switch (func.info->family)
            {
            case XC_FAMILY_LDA:
            {
                constexpr int nr_batch_size = 1024;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ir_start = 0; ir_start < nrxx; ir_start += nr_batch_size)
                {
                    const int ir_end = std::min(ir_start + nr_batch_size, nrxx);
                    const int nrxx_thread = ir_end - ir_start;
                    xc_lda_exc_vxc(
                        &func, nrxx_thread, rho.data() + ir_start * nspin, exc.data() + ir_start,
                        vrho.data() + ir_start * nspin);
                }
                break;
            }
            case XC_FAMILY_GGA:
            case XC_FAMILY_HYB_GGA:
            {
                constexpr int nr_batch_size = 1024;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ir_start = 0; ir_start < nrxx; ir_start += nr_batch_size)
                {
                    const int ir_end = std::min(ir_start + nr_batch_size, nrxx);
                    const int nrxx_thread = ir_end - ir_start;
                    xc_gga_exc_vxc(
                        &func, nrxx_thread, rho.data() + ir_start * nspin,
                        sigma.data() + ir_start * ((1 == nspin) ? 1 : 3), exc.data() + ir_start,
                        vrho.data() + ir_start * nspin, vsigma.data() + ir_start * ((1 == nspin) ? 1 : 3));
                }
                break;
            }
            default:
            {
                throw std::domain_error(
                    "func.info->family =" + std::to_string(func.info->family) + " unfinished in " +
                    std::string(__FILE__) + " line " + std::to_string(__LINE__));
            }
            }
        }
        ModuleBase::timer::end("Libxc", "xc_lda/gga_exc_vxc");

        // added by jghan, 2024-10-10
        double factor = 1.0;
        if (scaling_factor)
        {
            std::map<int, double>::const_iterator pair_factor = scaling_factor->find(func.info->number);
            if (pair_factor != scaling_factor->end())
            {
                factor = pair_factor->second;
            }
        }

        // Keep the established energy accumulation and reduction order.  In
        // gga_grad=2, reverse every sanitizer now, apply the component scaling,
        // and aggregate before reversing the shared mapped-density graph once.
        etxc += XC_Functional_Libxc::convert_etxc(nspin, nrxx, energy_mask, rho, exc) * factor;
        if (use_lca)
        {
            const XC_Functional_Libxc::LibxcWeightedDerivatives weighted =
                XC_Functional_Libxc::make_libxc_weighted_derivatives(
                    func, nspin, nrxx, energy_mask, rho, sigma, exc, vrho, vsigma);
            for (std::size_t index = 0; index < sf_weighted.drho.size(); ++index)
            {
                sf_weighted.drho[index] += factor * weighted.drho[index];
            }
            for (std::size_t index = 0; index < weighted.dsigma.size(); ++index)
            {
                sf_weighted.dsigma[index] += factor * weighted.dsigma[index];
            }
        }
        else
        {
            const std::pair<double, ModuleBase::matrix> vtxc_v = XC_Functional_Libxc::convert_vtxc_v(
                func, nspin, nrxx, sgn.first, sgn.second, rho, gdr, vrho, vsigma, tpiba, chr);
            vtxc += std::get<0>(vtxc_v) * factor;
            const ModuleBase::matrix v_scaled = std::get<1>(vtxc_v) * factor;
            ModuleBase::matrix::add_openmp(v, v_scaled);
        }
    } // end for( xc_func_type &func : funcs )

    if (use_lca)
    {
        v = XC_Functional_Libxc::reverse_ncl_sf_discrete(
            nrxx, sf_data, sf_weighted.drho, sf_weighted.dsigma, tpiba, chr);
    }

    if (4 == nspin_in && !use_lca)
    {
        v = XC_Functional_Libxc::convert_v_nspin4(nrxx, chr, amag, v, has_mag);
    }

    if (use_lca)
    {
        // Define vtxc from the potential that this routine actually returns.
        // The nonlinear core density belongs to the XC energy graph, but the
        // electronic variational density here is the four-channel valence
        // density stored in chr->rho.
        vtxc = 0.0;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) reduction(+ : vtxc) schedule(static, 256)
#endif
        for (int channel = 0; channel < 4; ++channel)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                vtxc += v(channel, ir) * chr->rho[channel][ir];
            }
        }
    }

//-------------------------------------------------
// for MPI, reduce the exchange-correlation energy
//-------------------------------------------------
#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif

    etxc *= omega / chr->rhopw->nxyz;
    vtxc *= omega / chr->rhopw->nxyz;

    XC_Functional_Libxc::finish_func(funcs);

    ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_libxc");
    return std::make_tuple(etxc, vtxc, std::move(v));
}

// the interface to libxc xc_mgga_exc_vxc(xc_func,n,rho,grho,laplrho,tau,e,v1,v2,v3,v4)
// xc_func : LIBXC data type, contains information on xc functional
// n: size of array, nspin*nnr
// rho,grho,laplrho: electron density, its gradient and laplacian
// tau(kin_r): kinetic energy density
// e: energy density
// v1-v4: derivative of energy density w.r.t rho, gradient, laplacian and tau
// v1 and v2 are combined to give v; v4 goes into vofk

// XC_POLARIZED, XC_UNPOLARIZED: internal flags used in LIBXC, denote the polarized(nspin=1) or unpolarized(nspin=2)
// calculations, definition can be found in xc.h from LIBXC

// [etxc, vtxc, v, vofk] = XC_Functional::v_xc(...)
std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> XC_Functional_Libxc::v_xc_meta(
    const std::vector<int> &func_id,
    const int &nrxx,     // number of real-space grid
    const double &omega, // volume of cell
    const double tpiba,
    const Charge *const chr,
    const int nspin,
    const double hybrid_alpha,
    const double hse_omega)
{
    ModuleBase::TITLE("XC_Functional_Libxc", "v_xc_meta");
    ModuleBase::timer::start("XC_Functional_Libxc", "v_xc_meta");

    // output of the subroutine
    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(nspin, nrxx);
    ModuleBase::matrix vofk(nspin, nrxx);
    ModuleBase::matrix voflapl(nspin, nrxx);

    const bool tb09 = XC_Functional::is_tb09();
    const bool tb09_spinor = tb09 && nspin == 4;
    const int density_spins = tb09_spinor ? 2 : nspin;
    std::vector<double> rho;
    if (tb09_spinor)
    {
        rho.resize(nrxx * nspin);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            // The pseudopotential core charge carries no spin polarization.
            rho[ir * nspin] = chr->rho[0][ir] + chr->rho_core[ir];
            for (int is = 1; is < nspin; ++is)
            {
                rho[ir * nspin + is] = chr->rho[is][ir];
            }
        }
    }
    else
    {
        rho = XC_Functional_Libxc::convert_rho(nspin, nrxx, chr);
    }
    const bool need_laplacian = XC_Functional::get_need_laplacian();
    std::vector<std::vector<ModuleBase::Vector3<double>>> gdr;
    std::vector<double> lapl;
    XC_Functional_Libxc::cal_gdr_and_lapl(nspin, nrxx, rho, tpiba, chr, gdr, lapl, need_laplacian);

    // Libxc uses half the orbital gradient norm squared for tau.
    std::vector<double> kin_r(nrxx * nspin);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static, 1024)
#endif
    for (int is = 0; is < nspin; ++is)
    {
        for (int ir = 0; ir < nrxx; ++ir)
        {
            kin_r[ir * nspin + is] = chr->kin_r[is][ir] / 2.0;
        }
    }
    if (tb09 && !chr->tb09_core_tau.empty())
    {
        for (int ir = 0; ir < nrxx; ++ir)
        {
            // A closed frozen shell contributes only charge in the Pauli representation.
            const double core = chr->tb09_core_tau[ir];
            if (nspin == 2)
            {
                kin_r[2 * ir] += 0.5 * core;
                kin_r[2 * ir + 1] += 0.5 * core;
            }
            else
            {
                kin_r[nspin * ir] += core;
            }
        }
    }

    std::vector<double> sigma;
    std::vector<std::array<double, 3>> spin_direction;
    if (tb09_spinor)
    {
        XC_Functional_Libxc::Tb09SpinChannels channels =
            XC_Functional_Libxc::make_tb09_spin_channels(rho, gdr, lapl, kin_r);
        rho = std::move(channels.rho);
        sigma = std::move(channels.sigma);
        lapl = std::move(channels.lapl);
        kin_r = std::move(channels.tau);
        spin_direction = std::move(channels.direction);
    }
    else
    {
        sigma = XC_Functional_Libxc::convert_sigma(gdr);
    }

    if (tb09)
    {
        const std::vector<double> &params = XC_Functional::get_runtime_parameters().xc_exch_ext;
        double c = 0.0;
        if (params.empty())
        {
            double gradient_ratio_sum = XC_Functional_Libxc::tb09_gradient_sum(density_spins, rho, sigma);
#ifdef __MPI
            Parallel_Reduce::reduce_pool(gradient_ratio_sum);
#endif
            // Every FFT point represents the same volume, including points with zero integrand.
            const double grid_gradient_mean = gradient_ratio_sum / chr->rhopw->nxyz;
            const double one_center_gradient_mean = chr->tb09_one_center_gradient / omega;
            const double mean_gradient_ratio = grid_gradient_mean + one_center_gradient_mean;
            if (!std::isfinite(mean_gradient_ratio) || mean_gradient_ratio < 0.0)
            {
                throw std::runtime_error(
                    FmtCore::format(
                        "Invalid automatic TB09 c integral: grid %.12g, one-center %+.12g (bohr^-1)",
                        grid_gradient_mean, one_center_gradient_mean));
            }
            c = XC_Functional_Libxc::tb09_c_from_gradient(mean_gradient_ratio);
            std::cout << FmtCore::format(
                " TB09 c (auto) = %.12g  mean |grad rho|/rho (bohr^-1) = %.12g\n", c, mean_gradient_ratio);
            std::cout << FmtCore::format(
                " TB09 mean gradient terms (bohr^-1): grid %.12g  one-center %+.12g\n", grid_gradient_mean,
                one_center_gradient_mean);
        }
        else
        {
            c = params[1];
        }
        chr->tb09_applied_c = c;
        const std::vector<double> local_potential =
            XC_Functional_Libxc::v_xc_tb09(density_spins, rho, sigma, lapl, kin_r, c);
        if (tb09_spinor)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                const double v_up = local_potential[ir * density_spins];
                const double v_down = local_potential[ir * density_spins + 1];
                const std::array<double, 4> pauli =
                    XC_Functional_Libxc::tb09_pauli_potential(v_up, v_down, spin_direction[ir]);
                for (int is = 0; is < nspin; ++is)
                {
                    v(is, ir) = pauli[is];
                }
            }
        }
        for (int is = 0; is < nspin; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                if (!tb09_spinor)
                {
                    v(is, ir) = local_potential[ir * nspin + is];
                }
                vtxc += v(is, ir) * chr->rho[is][ir];
            }
        }
#ifdef __MPI
        Parallel_Reduce::reduce_pool(vtxc);
#endif
        vtxc *= omega / chr->rhopw->nxyz;

        // TB09 defines a multiplicative potential and has no XC energy.
        ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_meta");
        return std::make_tuple(etxc, vtxc, std::move(v), std::move(vofk));
    }

    const int polarization = nspin == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(func_id, polarization, hybrid_alpha, hse_omega);

    std::vector<double> exc(nrxx);
    std::vector<double> vrho(nrxx * nspin);
    std::vector<double> vsigma(nrxx * ((1 == nspin) ? 1 : 3));
    std::vector<double> vtau(nrxx * nspin);
    std::vector<double> vlapl(nrxx * nspin);

    constexpr double rho_th = 1e-8;
    constexpr double grho_th = 1e-12;
    constexpr double tau_th = 1e-8;
    // sgn for threshold mask
    std::vector<double> sgn(nrxx * nspin);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int i = 0; i < nrxx * nspin; ++i)
    {
        sgn[i] = 1.0;
    }

    if (nspin == 1)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            if (rho[ir] < rho_th || sqrt(std::abs(sigma[ir])) < grho_th || std::abs(kin_r[ir]) < tau_th)
            {
                sgn[ir] = 0.0;
            }
        }
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            if (rho[ir * 2] < rho_th || sqrt(std::abs(sigma[ir * 3])) < grho_th || std::abs(kin_r[ir * 2]) < tau_th)
            {
                sgn[ir * 2] = 0.0;
            }
            if (rho[ir * 2 + 1] < rho_th || sqrt(std::abs(sigma[ir * 3 + 2])) < grho_th ||
                std::abs(kin_r[ir * 2 + 1]) < tau_th)
            {
                sgn[ir * 2 + 1] = 0.0;
            }
        }
    }

    for (xc_func_type &func : funcs)
    {
        assert(func.info->family == XC_FAMILY_MGGA);

        ModuleBase::timer::start("Libxc", "xc_mgga_exc_vxc");
        constexpr int nr_batch_size = 1024;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ir_start = 0; ir_start < nrxx; ir_start += nr_batch_size)
        {
            const int ir_end = std::min(ir_start + nr_batch_size, nrxx);
            const int nrxx_thread = ir_end - ir_start;
            xc_mgga_exc_vxc(
                &func, nrxx_thread, rho.data() + ir_start * nspin, sigma.data() + ir_start * ((1 == nspin) ? 1 : 3),
                lapl.data() + ir_start * nspin, kin_r.data() + ir_start * nspin, exc.data() + ir_start,
                vrho.data() + ir_start * nspin, vsigma.data() + ir_start * ((1 == nspin) ? 1 : 3),
                vlapl.data() + ir_start * nspin, vtau.data() + ir_start * nspin);
        }
        ModuleBase::timer::end("Libxc", "xc_mgga_exc_vxc");

        // process etxc
        for (int is = 0; is != nspin; ++is)
        {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : etxc) schedule(static, 256)
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
#ifdef __EXX
                if (func.info->number == XC_MGGA_X_SCAN && XC_Functional::get_func_type() == 5)
                {
                    exc[ir] *= (1.0 - XC_Functional::get_hybrid_alpha());
                }
#endif
                etxc += ModuleBase::e2 * exc[ir] * rho[ir * nspin + is] * sgn[ir * nspin + is];
            }
        }

        // process vtxc
#ifdef _OPENMP
#pragma omp parallel for collapse(2) reduction(+ : vtxc) schedule(static, 256)
#endif
        for (int is = 0; is < nspin; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
#ifdef __EXX
                if (func.info->number == XC_MGGA_X_SCAN && XC_Functional::get_func_type() == 5)
                {
                    vrho[ir * nspin + is] *= (1.0 - XC_Functional::get_hybrid_alpha());
                }
#endif
                const double v_tmp = ModuleBase::e2 * vrho[ir * nspin + is] * sgn[ir * nspin + is];
                v(is, ir) += v_tmp;
                vtxc += v_tmp * chr->rho[is][ir];
            }
        }

        // process vsigma
        std::vector<std::vector<ModuleBase::Vector3<double>>> h(nspin, std::vector<ModuleBase::Vector3<double>>(nrxx));
        if (1 == nspin)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
#ifdef __EXX
                if (func.info->number == XC_MGGA_X_SCAN && XC_Functional::get_func_type() == 5)
                {
                    vsigma[ir] *= (1.0 - XC_Functional::get_hybrid_alpha());
                }
#endif
                h[0][ir] = 2.0 * gdr[0][ir] * vsigma[ir] * 2.0 * sgn[ir];
            }
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 64)
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
#ifdef __EXX
                if (func.info->number == XC_MGGA_X_SCAN && XC_Functional::get_func_type() == 5)
                {
                    vsigma[ir * 3] *= (1.0 - XC_Functional::get_hybrid_alpha());
                    vsigma[ir * 3 + 1] *= (1.0 - XC_Functional::get_hybrid_alpha());
                    vsigma[ir * 3 + 2] *= (1.0 - XC_Functional::get_hybrid_alpha());
                }
#endif
                h[0][ir] = 2.0 * (gdr[0][ir] * vsigma[ir * 3] * sgn[ir * 2] * 2.0 +
                                     gdr[1][ir] * vsigma[ir * 3 + 1] * sgn[ir * 2] * sgn[ir * 2 + 1]);
                h[1][ir] = 2.0 * (gdr[1][ir] * vsigma[ir * 3 + 2] * sgn[ir * 2 + 1] * 2.0 +
                                     gdr[0][ir] * vsigma[ir * 3 + 1] * sgn[ir * 2] * sgn[ir * 2 + 1]);
            }
        }

        // define two dimensional array dh [ nspin, nrxx ]
        std::vector<std::vector<double>> dh(nspin, std::vector<double>(nrxx));
        for (int is = 0; is != nspin; ++is)
        {
            XC_Functional::grad_dot(h[is].data(), dh[is].data(), chr->rhopw, tpiba);
        }

        double rvtxc = 0.0;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) reduction(+ : rvtxc) schedule(static, 256)
#endif
        for (int is = 0; is < nspin; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                // Use valence-only density (chr->rho), not the total density
                // (rho, which includes the NLCC core charge). vtxc must be
                // \int v_xc * rho_valence so that the stress decomposition
                // -(etxc - vtxc)/omega + stress_cc is consistent; including
                // the core charge here double-counts the core contribution
                // in the diagonal analytical stress.
                rvtxc += dh[is][ir] * chr->rho[is][ir];
                v(is, ir) -= dh[is][ir];
            }
        }
        vtxc -= rvtxc;

        // process vtau and vlapl
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static, 1024)
#endif
        for (int is = 0; is < nspin; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
#ifdef __EXX
                if (func.info->number == XC_MGGA_X_SCAN && XC_Functional::get_func_type() == 5)
                {
                    vtau[ir * nspin + is] *= (1.0 - XC_Functional::get_hybrid_alpha());
                    vlapl[ir * nspin + is] *= (1.0 - XC_Functional::get_hybrid_alpha());
                }
#endif
                vofk(is, ir) += vtau[ir * nspin + is] * sgn[ir * nspin + is];
                voflapl(is, ir) += vlapl[ir * nspin + is] * sgn[ir * nspin + is];
            }
        }
    }

    // v_xc += nabla^2(vlapl) where vlapl = d(rho*eps_xc)/d(nabla^2 rho)
    if (need_laplacian)
    {
        const int ng = chr->rhopw->npw;
        const double tpiba2 = tpiba * tpiba;
        std::vector<double> lapl_r(nrxx);
        std::vector<std::complex<double>> lapl_g(ng);
        for (int is = 0; is < voflapl.nr; is++)
        {
            for (int ir = 0; ir < nrxx; ir++)
            {
                lapl_r[ir] = voflapl(is, ir);
            }
            chr->rhopw->real2recip(lapl_r.data(), lapl_g.data());
            for (int ig = 0; ig < ng; ig++)
            {
                double g2 = 0.0;
                for (int i = 0; i < 3; i++)
                {
                    g2 += chr->rhopw->gcar[ig][i] * chr->rhopw->gcar[ig][i];
                }
                lapl_g[ig] *= -g2 * tpiba2;
            }
            chr->rhopw->recip2real(lapl_g.data(), lapl_r.data());
            for (int ir = 0; ir < nrxx; ir++)
            {
                double vlapl_corr = ModuleBase::e2 * lapl_r[ir];
                v(is, ir) += vlapl_corr;
                vtxc += vlapl_corr * chr->rho[is][ir];
            }
        }
    }

    //-------------------------------------------------
    // for MPI, reduce the exchange-correlation energy
    //-------------------------------------------------
#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif

    etxc *= omega / chr->rhopw->nxyz;
    vtxc *= omega / chr->rhopw->nxyz;

    XC_Functional_Libxc::finish_func(funcs);

    ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_meta");
    return std::make_tuple(etxc, vtxc, std::move(v), std::move(vofk));
}

#endif
