#ifdef __LIBXC

#include "libxc_abacus.h"
#include "libxc_tb09.h"
#include "source_base/constants.h"
#include "source_base/formatter.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/charge.h"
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
std::vector<double> pack_kinetic_density(const int nspin, const int nrxx, const Charge *const chr)
{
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
    return kin_r;
}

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

    std::vector<double> kin_r = pack_kinetic_density(nspin, nrxx, chr);
    if (!chr->tb09_core_tau.empty())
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
    return std::make_tuple(0.0, vtxc, std::move(v), std::move(vofk));
}
} // namespace

// Evaluate a meta-GGA over the FFT grid. For energy functionals, v contains
// the density, gradient and Laplacian contributions, and vofk holds dE/dtau.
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

    const bool need_laplacian = XC_Functional::get_need_laplacian();
    if (XC_Functional::is_tb09())
    {
        const std::vector<double> &params = XC_Functional::get_runtime_parameters().xc_exch_ext;
        std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> result =
            evaluate_tb09_grid(nrxx, omega, tpiba, chr, nspin, need_laplacian, params);
        ModuleBase::timer::end("XC_Functional_Libxc", "v_xc_meta");
        return result;
    }

    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(nspin, nrxx);
    ModuleBase::matrix vofk(nspin, nrxx);
    ModuleBase::matrix voflapl(nspin, nrxx);

    const int polarization = nspin == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(func_id, polarization, hybrid_alpha, hse_omega);

    const std::vector<double> rho = XC_Functional_Libxc::convert_rho(nspin, nrxx, chr);
    std::vector<std::vector<ModuleBase::Vector3<double>>> gdr;
    std::vector<double> lapl;
    XC_Functional_Libxc::cal_gdr_and_lapl(nspin, nrxx, rho, tpiba, chr, gdr, lapl, need_laplacian);
    const std::vector<double> sigma = XC_Functional_Libxc::convert_sigma(gdr);
    const std::vector<double> kin_r = pack_kinetic_density(nspin, nrxx, chr);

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
