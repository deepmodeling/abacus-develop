// This file contains interface to xc_functional class:
// 1. v_xc : which takes rho as input, and v_xc as output
// 2. v_xc_libxc : which does the same thing as v_xc, but calling libxc
// NOTE : it is only used for nspin = 1 and 2, the nspin = 4 case is treated in v_xc
// 3. v_xc_meta : which takes rho and tau as input, and v_xc as output

#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "xc_functional.h"

#include "xc_functional_ncgga_sf.h"

#include <utility>

#ifdef __LIBXC
#include "libxc_abacus.h"
#ifdef __EXX
#include "source_hamilt/module_xc/exx_info.h"
#endif
#endif
#include "source_hamilt/module_vdw/nonlocal_xc.h"

// [etxc, vtxc, v] = XC_Functional::v_xc(...)
std::tuple<double, double, ModuleBase::matrix> XC_Functional::v_xc(
    const int &nrxx,
    const Charge *const chr,
    const UnitCell *ucell,
    const int nspin,
    const bool domag,
    const bool domag_z,
    const int gga_grad,
    const double hybrid_alpha,
    const double hse_omega)
{
    return v_xc(nrxx, chr, ucell, nspin, domag, domag_z, gga_grad, hybrid_alpha, hse_omega, false);
}

std::tuple<double, double, ModuleBase::matrix> XC_Functional::v_xc(
    const int &nrxx,
    const Charge *const chr,
    const UnitCell *ucell,
    const int nspin,
    const bool domag,
    const bool domag_z,
    const int gga_grad,
    const double hybrid_alpha,
    const double hse_omega,
    const bool use_gpu)
{
    ModuleBase::TITLE("XC_Functional", "v_xc");

    if (use_libxc)
    {
#ifdef __LIBXC
        if (is_tb09())
        {
            std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> meta_gga_outputs =
                XC_Functional_Libxc::v_xc_meta(
                    get_func_id(), nrxx, ucell->omega, ucell->tpiba, chr, nspin, hybrid_alpha, hse_omega);
            return std::make_tuple(
                std::get<0>(meta_gga_outputs), std::get<1>(meta_gga_outputs), std::move(std::get<2>(meta_gga_outputs)));
        }
        return XC_Functional_Libxc::v_xc_libxc(
            XC_Functional::get_func_id(), nrxx, ucell->omega, ucell->tpiba, chr, nspin, domag, domag_z, gga_grad,
            &(scaling_factor_xc), hybrid_alpha, hse_omega, use_gpu);
#else
        ModuleBase::WARNING_QUIT("v_xc", "compile with LIBXC");
#endif
    }

    // Evaluate the regularized mapped-density local-collinear graph.
    if (nspin == 4 && (domag || domag_z) && gga_grad == 2)
    {
        return ModuleXC::NCGGA_SF_Builtin::v_xc_ncgga_sf_builtin(nrxx, ucell->omega, ucell->tpiba, chr);
    }

    ModuleBase::timer::start("XC_Functional", "v_xc");

    // Exchange-Correlation potential Vxc(r) from n(r)
    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(nspin, nrxx);

    // the square of the e charge
    // in Rydeberg unit, so * 2.0.
    double e2 = 2.0;
    double vanishing_charge = 1.0e-10;

    if (nspin == 1 || (nspin == 4 && !domag && !domag_z))
    {
        // spin-unpolarized case
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : etxc) reduction(+ : vtxc)
#endif
        for (int ir = 0; ir < nrxx; ir++)
        {
            // total electron charge density
            double rhox = chr->rho[0][ir] + chr->rho_core[ir];
            double arhox = std::abs(rhox);
            if (arhox > vanishing_charge)
            {
                double exc = 0.0;
                double vxc = 0.0;
                XC_Functional::xc(arhox, exc, vxc);
                v(0, ir) = e2 * vxc;
                // consider the total charge density
                etxc += e2 * exc * rhox;
                // only consider chr->rho
                vtxc += v(0, ir) * chr->rho[0][ir];
            } // endif
        } // enddo
    }
    else if (nspin == 2)
    {
        // spin-polarized case
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : etxc) reduction(+ : vtxc)
#endif
        for (int ir = 0; ir < nrxx; ir++)
        {
            double rhox = chr->rho[0][ir] + chr->rho[1][ir] + chr->rho_core[ir];
            double arhox = std::abs(rhox);

            if (arhox > vanishing_charge)
            {
                double zeta = (chr->rho[0][ir] - chr->rho[1][ir]) / arhox;

                if (std::abs(zeta) > 1.0)
                {
                    zeta = (zeta > 0.0) ? 1.0 : (-1.0);
                }

                double rhoup = arhox * (1.0 + zeta) / 2.0;
                double rhodw = arhox * (1.0 - zeta) / 2.0;
                double exc = 0.0;
                double vxc[2];
                XC_Functional::xc_spin(arhox, zeta, exc, vxc[0], vxc[1]);

                for (int is = 0; is < nspin; is++)
                {
                    v(is, ir) = e2 * vxc[is];
                }

                etxc += e2 * exc * rhox;
                vtxc += v(0, ir) * chr->rho[0][ir] + v(1, ir) * chr->rho[1][ir];
            }
        }
    }
    else if (nspin == 4)
    {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : etxc) reduction(+ : vtxc)
#endif
        for (int ir = 0; ir < nrxx; ir++)
        {
            double amag = sqrt(pow(chr->rho[1][ir], 2) + pow(chr->rho[2][ir], 2) + pow(chr->rho[3][ir], 2));
            double rhox = chr->rho[0][ir] + chr->rho_core[ir];
            double arhox = std::abs(rhox);

            if (arhox > vanishing_charge)
            {
                double zeta = amag / arhox;
                double exc = 0.0;
                double vxc[2];

                if (std::abs(zeta) > 1.0)
                {
                    zeta = (zeta > 0.0) ? 1.0 : (-1.0);
                }

                if (use_libxc)
                {
#ifdef __LIBXC
                    double rhoup = arhox * (1.0 + zeta) / 2.0;
                    double rhodw = arhox * (1.0 - zeta) / 2.0;
                    XC_Functional_Libxc::xc_spin_libxc(
                        XC_Functional::get_func_id(), rhoup, rhodw, exc, vxc[0], vxc[1], hybrid_alpha, hse_omega);
#else
                    ModuleBase::WARNING_QUIT("v_xc", "compile with LIBXC");
#endif
                }
                else
                {
                    double rhoup = arhox * (1.0 + zeta) / 2.0;
                    double rhodw = arhox * (1.0 - zeta) / 2.0;
                    XC_Functional::xc_spin(arhox, zeta, exc, vxc[0], vxc[1]);
                }

                etxc += e2 * exc * rhox;

                v(0, ir) = e2 * (0.5 * (vxc[0] + vxc[1]));
                vtxc += v(0, ir) * chr->rho[0][ir];

                double vs = 0.5 * (vxc[0] - vxc[1]);
                if (amag > vanishing_charge)
                {
                    for (int ipol = 1; ipol < 4; ipol++)
                    {
                        v(ipol, ir) = e2 * vs * chr->rho[ipol][ir] / amag;
                        vtxc += v(ipol, ir) * chr->rho[ipol][ir];
                    }
                }
            }
        }
    }
    // energy terms, local-density contributions

    // add gradient corrections (if any)
    // mohan modify 2009-12-15

    // the dummy variable dum contains gradient correction to stress
    // which is not used here
    std::vector<double> dum;
    gradcorr(
        etxc, vtxc, v, chr, chr->rhopw, ucell, dum, false, nspin, domag, domag_z, gga_grad, hybrid_alpha, hse_omega);

    // parallel code : collect vtxc,etxc
    // mohan add 2008-06-01
#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif
    etxc *= ucell->omega / chr->rhopw->nxyz;
    vtxc *= ucell->omega / chr->rhopw->nxyz;
    vdw::add_rvv10(runtime_parameters, *chr, etxc, vtxc, v);

    ModuleBase::timer::end("XC_Functional", "v_xc");
    return std::make_tuple(etxc, vtxc, std::move(v));
}
