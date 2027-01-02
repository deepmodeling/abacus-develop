#ifdef __LIBXC

#include "libxc_abacus.h"
#include "libxc_tb09.h"
#include "source_base/constants.h"
#include "source_base/formatter.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_vdw/nonlocal_xc.h"
#include "xc_functional.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
double tb09_cell_c(
    const int density_spins,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    const double omega,
    const Charge *const chr,
    const std::vector<double> &params)
{
    if (!params.empty())
    {
        return params[1];
    }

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
        const std::string message = FmtCore::format(
            "Invalid automatic TB09 c integral: grid %.12g, one-center %+.12g (bohr^-1)", grid_gradient_mean,
            one_center_gradient_mean);
        throw std::runtime_error(message);
    }
    const double c = XC_Functional_Libxc::tb09_c_from_gradient(mean_gradient_ratio);
    std::cout << FmtCore::format(
        " TB09 c (auto) = %.12g  mean |grad rho|/rho (bohr^-1) = %.12g\n", c, mean_gradient_ratio);
    std::cout << FmtCore::format(
        " TB09 mean gradient terms (bohr^-1): grid %.12g  one-center %+.12g\n", grid_gradient_mean,
        one_center_gradient_mean);
    return c;
}

std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> evaluate_tb09_grid(
    const int nrxx,
    const double omega,
    const double tpiba,
    const Charge *const chr,
    const int nspin,
    const bool need_laplacian,
    const std::vector<double> &params)
{
    const bool spinor = nspin == 4;
    const int density_spins = spinor ? 2 : nspin;
    std::vector<double> rho;
    if (spinor)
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
    std::vector<std::vector<ModuleBase::Vector3<double>>> gdr;
    std::vector<double> lapl;
    XC_Functional_Libxc::cal_gdr_and_lapl(nspin, nrxx, rho, tpiba, chr, gdr, lapl, need_laplacian);

    std::vector<double> kin_r =
        XC_Functional_Libxc::tb09_tau_grid(nspin, nrxx, chr->kin_r, chr->tb09_core_tau);
    std::vector<double> sigma;
    std::vector<std::array<double, 3>> spin_direction;
    if (spinor)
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

    const double c = tb09_cell_c(density_spins, rho, sigma, omega, chr, params);
    chr->tb09_applied_c = c;
    const std::vector<double> local_potential =
        XC_Functional_Libxc::v_xc_tb09(density_spins, rho, sigma, lapl, kin_r, c);
    ModuleBase::matrix v(nspin, nrxx);
    if (spinor)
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

    double vtxc = 0.0;
    for (int is = 0; is < nspin; ++is)
    {
        for (int ir = 0; ir < nrxx; ++ir)
        {
            if (!spinor)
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

    // TB09 supplies a multiplicative potential with no XC energy or kinetic operator.
    ModuleBase::matrix vofk(nspin, nrxx);
    double etxc = 0.0;
    vdw::add_rvv10(XC_Functional::get_runtime_parameters(), *chr, etxc, vtxc, v);
    return std::make_tuple(etxc, vtxc, std::move(v), std::move(vofk));
}
} // namespace

// Libxc returns derivatives with respect to rho, sigma, laplacian and tau.
// Combine the first three into v and return the kinetic derivative in vofk.
std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> XC_Functional_Libxc::v_xc_meta(
    const std::vector<int> &func_id,
    const int &nrxx,     // number of real-space grid
    const double &omega, // volume of cell
    const double tpiba,
    const Charge *const chr,
    const int nspin_in,
    const double hybrid_alpha,
    const double hse_omega)
{
    ModuleBase::TITLE("XC_Functional_Libxc", "v_xc_meta");
    ModuleBase::timer::start("XC_Functional_Libxc", "v_xc_meta");

    if (XC_Functional::is_tb09())
    {
        const bool need_laplacian = XC_Functional::get_need_laplacian();
        const std::vector<double> &params = XC_Functional::get_runtime_parameters().xc_exch_ext;
        std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> tb09_pot =
            evaluate_tb09_grid(nrxx, omega, tpiba, chr, nspin_in, need_laplacian, params);
        ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_meta");
        return tb09_pot;
    }

    const int nspin = nspin_in == 4 ? 2 : nspin_in;
    constexpr double vanishing_mag = 1.0e-10;
    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(nspin, nrxx);
    ModuleBase::matrix vofk(nspin, nrxx);
    ModuleBase::matrix voflapl(nspin, nrxx);

    const int polarization = nspin == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(
        func_id, polarization, hybrid_alpha, hse_omega);

    std::vector<double> rho;
    std::vector<double> amag;
    if (nspin_in == 4)
    {
        std::tie(rho, amag) = XC_Functional_Libxc::convert_rho_amag_nspin4(nspin, nrxx, chr);
    }
    else
    {
        rho = XC_Functional_Libxc::convert_rho(nspin, nrxx, chr);
    }
    const bool need_laplacian = XC_Functional::get_need_laplacian();
    std::vector<std::vector<ModuleBase::Vector3<double>>> gdr;
    std::vector<double> lapl;
    XC_Functional_Libxc::cal_gdr_and_lapl(nspin, nrxx, rho, tpiba, chr, gdr, lapl, need_laplacian);
    const std::vector<double> sigma = XC_Functional_Libxc::convert_sigma(gdr);

    std::vector<double> kin_r(nrxx * nspin);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int ir = 0; ir < nrxx; ++ir)
    {
        if (nspin_in == 4)
        {
            // Project onto the local magnetization axis, then convert Ry to Ha.
            double parallel = 0.0;
            if (amag[ir] > vanishing_mag)
            {
                for (int is = 1; is < 4; ++is)
                {
                    parallel += chr->rho[is][ir] * chr->kin_r[is][ir] / amag[ir];
                }
            }
            kin_r[2 * ir] = (chr->kin_r[0][ir] + parallel) / 4.0;
            kin_r[2 * ir + 1] = (chr->kin_r[0][ir] - parallel) / 4.0;
        }
        else
        {
            for (int is = 0; is < nspin; ++is)
            {
                kin_r[ir * nspin + is] = chr->kin_r[is][ir] / 2.0;
            }
        }
    }

    std::vector<double> exc(nrxx);
    std::vector<double> vrho(nrxx * nspin);
    std::vector<double> vsigma(nrxx * ((1 == nspin) ? 1 : 3));
    std::vector<double> vtau(nrxx * nspin);
    std::vector<double> vlapl(nrxx * nspin);

    constexpr double rho_th = 1e-8;
    constexpr double grho_th = 1e-12;
    constexpr double tau_th = 1e-8;
    std::vector<double> sgn(nrxx * nspin, 1.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
    for (int ir = 0; ir < nrxx; ++ir)
    {
        for (int is = 0; is < nspin; ++is)
        {
            const int index = ir * nspin + is;
            const int diagonal = nspin == 1 ? ir : 3 * ir + 2 * is;
            if (rho[index] < rho_th || sqrt(std::abs(sigma[diagonal])) < grho_th || std::abs(kin_r[index]) < tau_th)
            {
                sgn[index] = 0.0;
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

        // process vrho
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static, 256)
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

        std::vector<std::vector<double>> dh(nspin, std::vector<double>(nrxx));
        for (int is = 0; is != nspin; ++is)
        {
            XC_Functional::grad_dot(h[is].data(), dh[is].data(), chr->rhopw, tpiba);
        }

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static, 256)
#endif
        for (int is = 0; is < nspin; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                v(is, ir) -= dh[is][ir];
            }
        }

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
            }
        }
    }

    if (nspin_in == 4)
    {
        v = XC_Functional_Libxc::convert_v_nspin4(nrxx, chr, amag, v, true);
        // The projection axis m/|m| also varies with the magnetization.
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            if (amag[ir] > vanishing_mag)
            {
                const double parallel = 2.0 * (kin_r[2 * ir] - kin_r[2 * ir + 1]);
                const double factor = 0.5 * (vofk(0, ir) - vofk(1, ir)) / amag[ir];
                for (int is = 1; is < 4; ++is)
                {
                    v(is, ir) += factor * (chr->kin_r[is][ir] - parallel * chr->rho[is][ir] / amag[ir]);
                }
            }
        }
        vofk = XC_Functional_Libxc::convert_v_nspin4(nrxx, chr, amag, vofk, true);
    }

    // Contract in the original spin basis with valence density only (exclude NLCC).
#ifdef _OPENMP
#pragma omp parallel for collapse(2) reduction(+ : vtxc) schedule(static, 256)
#endif
    for (int is = 0; is < nspin_in; ++is)
    {
        for (int ir = 0; ir < nrxx; ++ir)
        {
            vtxc += v(is, ir) * chr->rho[is][ir];
        }
    }

#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif

    etxc *= omega / chr->rhopw->nxyz;
    vtxc *= omega / chr->rhopw->nxyz;
    vdw::add_rvv10(XC_Functional::get_runtime_parameters(), *chr, etxc, vtxc, v);

    XC_Functional_Libxc::finish_func(funcs);

    ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_meta");
    return std::make_tuple(etxc, vtxc, std::move(v), std::move(vofk));
}

#endif
