#include "source_estate/module_charge/chg_tools.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <sstream>
#include <vector>

#include "source_base/complexmatrix.h"
#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/math_sphbes.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_threading.h"
#include "source_base/tool_title.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"

#include <cassert>
#include <cmath>
#include <new>

namespace module_charge
{

double sum_rho(double* const* rho,
               const int nspin0,
               const int nrxx,
               const double omega,
               const int nxyz)
{
    ModuleBase::TITLE("module_charge", "sum_rho");

    std::vector<double> sum_is(nspin0, 0.0);
    for (int is = 0; is < nspin0; is++)
    {
        for (int ir = 0; ir < nrxx; ir++)
        {
            sum_is[is] += rho[is][ir];
        }
    }

    // multiply the sum of charge density by a factor
    const double factor = omega / static_cast<double>(nxyz);
    for (int is = 0; is < nspin0; is++)
    {
        sum_is[is] *= factor;
    }

#ifdef __MPI
    Parallel_Reduce::reduce_pool(sum_is.data(), nspin0);
#endif

    double sum_rho = 0.0;
    for (int is = 0; is < nspin0; is++)
    {
        sum_rho += sum_is[is];
    }

    // mohan fixed bug 2010-01-18,
    // sum_rho may be smaller than 1, like Na bcc.
    // A NaN sum never satisfies sum_rho <= 0.1, so check it explicitly.
    if (std::isnan(sum_rho) || sum_rho <= 0.1)
    {
        // Diagnostic context: report per-spin electron counts plus rho
        // extrema. min/max and the number of negative grid points help
        // distinguish "rho driven negative by mixing" from "rho collapsed"
        // when reproducing intermittent CI failures (e.g. issue #7794).
        // For nspin0 == 1 the per-spin value equals the total; the extrema
        // still carry information there.
        double rho_min = std::numeric_limits<double>::max();
        double rho_max = std::numeric_limits<double>::lowest();
        long n_neg = 0;
        for (int is = 0; is < nspin0; ++is)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                const double v = rho[is][ir];
                rho_min = std::min(rho_min, v);
                rho_max = std::max(rho_max, v);
                n_neg += (v < 0.0) ? 1 : 0;
            }
        }
        // Rank-local on purpose: pool sums may differ in the last bits (or a
        // NaN may be present in a single pool), so pools can disagree on
        // entering this branch and any MPI collective here could hang.
        std::ostringstream diag;
        diag << "\nCan't find even an electron!"
             << "\nmodule_charge::sum_rho diagnostic:"
             << " nspin0 = " << nspin0
             << " nrxx = " << nrxx
             << " omega = " << omega
             << " nxyz = " << nxyz
             << " per-spin sum_rho =";
        for (int is = 0; is < nspin0; ++is)
        {
            diag << " " << sum_is[is];
        }
        diag << " (total = " << sum_rho << ")"
             << " rank-local rho min = " << rho_min
             << " max = " << rho_max
             << " negative grid points = " << n_neg;
        ModuleBase::WARNING_QUIT("module_charge::sum_rho", diag.str());
    }

    return sum_rho;
}

double cal_rho2ne(const double* rho_in,
                  const int nrxx,
                  const double omega,
                  const int nxyz)
{
    assert(nxyz > 0); // mohan add 2025-12-02

    double ne = 0.0;
    for (int ir = 0; ir < nrxx; ir++)
    {
        ne += rho_in[ir];
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(ne);
#endif
    ne = ne * omega / static_cast<double>(nxyz);

    return ne;
}

void check_rho(double* const* rho,
               const int nspin,
               const int nrxx,
               const double omega,
               const int nxyz,
               const double nelec)
{
    ModuleBase::TITLE("module_charge", "check_rho");

    assert(rho != nullptr);
    assert(nelec > 0.0);

    if (nspin == 1 || nspin == 4)
    {
        const double ne = cal_rho2ne(rho[0], nrxx, omega, nxyz);
        if (std::abs(ne - nelec) > 1.0e-6)
        {
            ModuleBase::WARNING("Charge", "Charge is not equal to the number of electrons!");
        }
    }
    else if (nspin == 2)
    {
        // for spin up
        const double ne_up = cal_rho2ne(rho[0], nrxx, omega, nxyz);
        if (ne_up < 0.0)
        {
            ModuleBase::WARNING_QUIT("Charge",
                "Number of spin-down electrons set in starting magnetization exceeds all available.");
        }
        // for spin down
        const double ne_dn = cal_rho2ne(rho[1], nrxx, omega, nxyz);
        if (ne_dn < 0.0)
        {
            ModuleBase::WARNING_QUIT("Charge",
                "Number of spin-up electrons set in starting magnetization exceeds all available.");
        }
        // for total charge
        if (std::abs(ne_up + ne_dn - nelec) > 1.0e-6)
        {
            ModuleBase::WARNING("Charge", "Charge is not equal to the number of electrons!");
        }
    }
}

void non_linear_core_correction(const NlcCtx& ctx,
                                double* rhocg)
{
    ModuleBase::TITLE("module_charge", "drhoc");

    const bool numeric = ctx.numeric;
    const double omega = ctx.omega;
    const double tpiba2 = ctx.tpiba2;
    const int mesh = ctx.mesh;
    const double* r = ctx.r;
    const double* rab = ctx.rab;
    const double* rhoc = ctx.rhoc;
    const double* gg_uniq = ctx.gg_uniq;
    const int ngg = ctx.ngg;

    // use labmda instead of repeating codes
    const std::function<void(int, int)> kernel = [&](int num_threads, int thread_id)
    {

    double gx = 0.0;
    double rhocg1 = 0.0;
    std::vector<double> aux_vec;

    // here we compute the fourier transform is the charge in numeric form
    if (numeric)
    {
        aux_vec.resize(mesh);
        double* aux = aux_vec.data();
        // G=0 term

        int igl0 = 0;
        if (gg_uniq [0] < 1.0e-8)
        {
            // single thread term
            if (thread_id == 0)
            {
                for (int ir = 0;ir < mesh; ir++)
                {
                    aux [ir] = r [ir] * r [ir] * rhoc [ir];
                }
                ModuleBase::Integral::Simpson_Integral(mesh, aux, rab, rhocg1);
                //rhocg [1] = fpi * rhocg1 / omega;
                rhocg [0] = ModuleBase::FOUR_PI * rhocg1 / omega;//mohan modify 2008-01-19
            }
            igl0 = 1;
        }

        int igl_beg, igl_end;
        // exclude igl0
        ModuleBase::TASK_DIST_1D(num_threads, thread_id, ngg - igl0, igl_beg, igl_end);
        igl_beg += igl0;
        igl_end += igl_beg;

        // G <> 0 term
        for (int igl = igl_beg; igl < igl_end;igl++)
        {
            gx = sqrt(gg_uniq[igl] * tpiba2);
            ModuleBase::Sphbes::Spherical_Bessel(mesh, r, gx, 0, aux);
            for (int ir = 0;ir < mesh; ir++)
            {
                aux [ir] = r[ir] * r[ir] * rhoc [ir] * aux [ir];
            } //  enddo
            ModuleBase::Integral::Simpson_Integral(mesh, aux, rab, rhocg1);
            rhocg [igl] = ModuleBase::FOUR_PI * rhocg1 / omega;
        } //  enddo
    }
    else
    {
        // here the case where the charge is in analytic form,
        // check old version before 2008-12-9
    }

    }; // end kernel

    // do not use omp parallel when this function is already in parallel block
    //
    // it is called in parallel block in Forces::cal_force_cc,
    // but not in other funtcion such as Stress_Func::stress_cc.
    ModuleBase::TRY_OMP_PARALLEL(kernel);

    return;
}

// Cache element radial Fourier transforms for reuse as ions move on a fixed cell and reciprocal grid.
void cal_core_rad(const UnitCell& ucell,
                  const bool* numeric,
                  const ModulePW::PW_Basis& rhopw,
                  ModuleBase::matrix* core_rad)
{
    ModuleBase::timer::start("module_charge", "cal_core_rad");
    bool has_core = false;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        has_core = has_core || ucell.atoms[it].ncpp.nlcc;
    }
    if (!has_core)
    {
        core_rad->create(0, 0);
        ModuleBase::timer::end("module_charge", "cal_core_rad");
        return;
    }
    core_rad->create(ucell.ntype, rhopw.ngg);
    for (int it = 0; it < ucell.ntype; ++it)
    {
        if (ucell.atoms[it].ncpp.nlcc)
        {
            assert(numeric != nullptr);
            NlcCtx nlc_ctx{
                numeric[it],
                ucell.omega,
                ucell.tpiba2,
                ucell.atoms[it].ncpp.msh,
                ucell.atoms[it].ncpp.r.data(),
                ucell.atoms[it].ncpp.rab.data(),
                ucell.atoms[it].ncpp.rho_atc.data(),
                rhopw.gg_uniq,
                rhopw.ngg
            };
            non_linear_core_correction(nlc_ctx, &(*core_rad)(it, 0));
        }
    }
    ModuleBase::timer::end("module_charge", "cal_core_rad");
}

void set_rho_core(const UnitCell& ucell,
                  const ModuleBase::ComplexMatrix& structure_factor,
                  const ModuleBase::matrix& core_rad,
                  double* rho_core,
                  std::complex<double>* rhog_core,
                  const ModulePW::PW_Basis& rhopw)
{
    ModuleBase::TITLE("module_charge", "set_rho_core");
    ModuleBase::timer::start("module_charge", "set_rho_core");
    bool has_core = false;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        has_core = has_core || ucell.atoms[it].ncpp.nlcc;
    }
    if (!has_core)
    {
        std::fill(rho_core, rho_core + rhopw.nrxx, 0.0);
        ModuleBase::timer::end("module_charge", "set_rho_core");
        return;
    }
    // Apply the current ionic structure factors to cached radial data before transforming the core density to real space.
    std::vector<std::complex<double>> vg(rhopw.npw);
    for (int it = 0; it < ucell.ntype; ++it)
    {
        if (ucell.atoms[it].ncpp.nlcc)
        {
            for (int ig = 0; ig < rhopw.npw; ++ig)
            {
                vg[ig] += structure_factor(it, ig) * core_rad(it, rhopw.ig2igg[ig]);
            }
        }
    }

    // for tmp use.
    for (int ig = 0; ig < rhopw.npw; ig++)
    {
        rhog_core[ig] = vg[ig];
    }

    if (rhopw.gamma_only)
    {
        rhopw.recip2real(vg.data(), rho_core);
    }
    else
    {
        // The charge diagnostics require both components of the inverse transform.
        std::complex<double>* core_grid = rhopw.fft_bundle.template get_auxr_data<double>();
        rhopw.recip2real(vg.data(), core_grid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int ir = 0; ir < rhopw.nrxx; ++ir)
        {
            rho_core[ir] = core_grid[ir].real();
        }
    }

    // test on the charge and computation of the core energy
    double rhoima = 0.0;
    double rhoneg = 0.0;
    for (int ir = 0; ir < rhopw.nrxx; ir++)
    {
        rhoneg += std::min(0.0, rhopw.fft_bundle.get_auxr_data<double>()[ir].real());
        rhoima += std::abs(rhopw.fft_bundle.get_auxr_data<double>()[ir].imag());
        // NOTE: Core charge is computed in reciprocal space and brought to real
        // space by FFT. For non smooth core charges (or insufficient cut-off)
        // this may result in negative values in some grid points.
        // Up to October 1999 the core charge was forced to be positive definite.
        // This induces an error in the force, and probably stress, calculation if
        // the number of grid points where the core charge would be otherwise neg
        // is large. The error disappears for sufficiently high cut-off, but may be
        // rather large and it is better to leave the core charge as it is.
        // If you insist to have it positive definite (with the possible problems
        // mentioned above) uncomment the following lines.  SdG, Oct 15 1999
    }

#ifdef __MPI
    // mohan fix bug 2011-04-03
    Parallel_Reduce::reduce_pool(rhoneg);
    Parallel_Reduce::reduce_pool(rhoima);
#endif

    // mohan changed 2010-2-2, make this same as in atomic_rho.
    // still lack something......
    rhoneg /= rhopw.nxyz * ucell.omega;
    rhoima /= rhopw.nxyz * ucell.omega;

    // calculate core_only exch-corr energy etxcc=E_xc[rho_core] if required
    // The term was present in previous versions of the code but it shouldn't
    ModuleBase::timer::end("module_charge", "set_rho_core");
}

double core_charge_form_factor(int mesh,
                               const double* r,
                               const double* rab,
                               const double* rho_atc,
                               double omega,
                               double k,
                               std::vector<double>& scratch)
{
    // radial FT: rho_core~(k) = 4pi/Omega * Int r^2 rho_atc(r) j0(kr) dr;
    // scratch is caller-owned and refilled here (no per-call allocation)
    ModuleBase::Sphbes::Spherical_Bessel(mesh, r, k, 0, scratch.data());
    for (int ir = 0; ir < mesh; ++ir)
    {
        scratch[ir] = r[ir] * r[ir] * rho_atc[ir] * scratch[ir];
    }
    double rhocg = 0.0;
    ModuleBase::Integral::Simpson_Integral(mesh, scratch.data(), rab, rhocg);
    return ModuleBase::FOUR_PI / omega * rhocg;
}

void set_drho_core(const UnitCell& ucell,
                   int iat,
                   int dir,
                   const ModuleBase::Vector3<double>& q_cart,
                   const ModulePW::PW_Basis& rhopw,
                   std::vector<std::complex<double>>& drhoc_g)
{
    ModuleBase::TITLE("module_charge", "set_drho_core");
    ModuleBase::timer::start("module_charge", "set_drho_core");
    const int npw = rhopw.npw;
    drhoc_g.clear();
    if (npw == 0 || iat < 0 || iat >= ucell.nat || dir < 0 || dir > 2)
    {
        ModuleBase::timer::end("module_charge", "set_drho_core");
        return;
    }
    const int it = ucell.iat2it[iat];
    if (!ucell.atoms[it].ncpp.nlcc)
    {
        ModuleBase::timer::end("module_charge", "set_drho_core");
        return;
    }

    // tau in cartesian bohr (lat0-scaled: tau is in direct units of latvec)
    const ModuleBase::Vector3<double> tau_cart = ucell.atoms[it].tau[ucell.iat2ia[iat]] * ucell.lat0;
    const pseudo& p = ucell.atoms[it].ncpp;

    drhoc_g.assign(npw, std::complex<double>(0.0, 0.0));
    // one scratch buffer reused across the G loop (the kernel allocates
    // nothing per call)
    std::vector<double> scratch(p.msh);

    for (int ig = 0; ig < npw; ++ig)
    {
        // w is in the scaled gcar units; K = tpiba * w is the physical
        // 1/bohr wavevector
        const ModuleBase::Vector3<double> w = rhopw.gcar[ig] + q_cart;
        const double w2 = w * w;
        // skip the |K| = 0 shell (dropped by compute_drho, zero density there)
        if (w2 < 1.0e-12)
        {
            continue;
        }
        const double k_phys = std::sqrt(w2) * ucell.tpiba;
        const double rhocg = core_charge_form_factor(p.msh, p.r.data(), p.rab.data(),
                                                     p.rho_atc.data(), ucell.omega, k_phys, scratch);

        // structure factor phase: exp(-i (G+q) . tau_iat). The sign is
        // load-bearing: exp(+i(G+q)tau) mirrors the core response to the
        // -tau site (for wurtzite B the mirror lands exactly on the N
        // sites of the other layer), which bn_cubic cannot expose (B at
        // the origin makes both conventions identical) but which showed
        // up element-by-element in the bn_hex matrix comparison against
        // QE dyn.G. QE addcore: e^{-i G tau} * e^{-i q tau}.
        const double phase = ModuleBase::TWO_PI * (w * tau_cart) / ucell.lat0;
        const std::complex<double> gtau(std::cos(phase), -std::sin(phase));

        // direction derivative: -i * tpiba * (G+q)_dir
        const double wdir = ucell.tpiba * w[dir];

        drhoc_g[ig] = std::complex<double>(0.0, -wdir) * rhocg * gtau;
    }
    ModuleBase::timer::end("module_charge", "set_drho_core");
}

} // namespace module_charge
