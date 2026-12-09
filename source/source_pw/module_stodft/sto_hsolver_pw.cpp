#include "sto_hsolver_pw.h"

#include "source_base/global_function.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/elecstate_tools.h"
#include "source_hamilt/hamilt_hs_adapter.h"

#include <algorithm>

template <typename T, typename Device>
void StoHSolverPW<T, Device>::solve(const UnitCell& ucell,
                                    hamilt::Hamilt<T, Device>* pHamilt,
                                    psi::Psi<T, Device>& psi,
                                    psi::Psi<T>& psi_cpu,
                                    elecstate::ElecState* pes,
                                    ModulePW::PW_Basis_K* wfc_basis,
                                    Stochastic_WF<T, Device>& stowf,
                                    const int istep,
                                    const int iter,
                                    std::ostream& log,
                                    const bool skip_charge, const double smearing_sigma)
{
    ModuleBase::TITLE("StoHSolverPW", "solve");
    ModuleBase::timer::start("StoHSolverPW", "solve");

    // This override never calls HSolverPW::solve, which is where the base class
    // normally establishes the pool communication context. Set it up here so that
    // hamiltSolvePsiK builds a diag_comm_info describing the real pool; otherwise it
    // would keep the defaults (rank 0, 1 process) and every reduction guarded by
    // diag_comm.nproc > 1 would be silently skipped.
    this->rank_in_pool = wfc_basis->poolrank;
    this->nproc_in_pool = wfc_basis->poolnproc;

    const int npwx = psi.get_nbasis();
    const int nbands = psi.get_nbands();
    const int nks = psi.get_nk();

    // prepare for the precondition of diagonalization
    std::vector<double> precondition(psi.get_nbasis(), 0.0);

    this->ethr_band.resize(psi.get_nbands(), this->diag_thr);

    // report if the specified diagonalization method is not supported
    const std::initializer_list<std::string> _methods = {"cg", "dav", "dav_subspace", "bpcg"};
    if (std::find(std::begin(_methods), std::end(_methods), this->method) == std::end(_methods))
    {
        ModuleBase::WARNING_QUIT("HSolverPW::solve", "This type of eigensolver is not supported!");
    }

    // the iterative eigensolvers see the Hamiltonian only through this operator
    hamilt::HamiltHSOperator<T, Device> op(pHamilt, wfc_basis);

    // Use the current SCF potential, not the atomic-density potential cached before SCF.
    const auto& potential = pes->pot->get_eff_v();
    double vmin = std::numeric_limits<double>::max();
    double vmax = -std::numeric_limits<double>::max();
    for (int i = 0; i < potential.nr * potential.nc; ++i)
    {
        vmin = std::min(vmin, potential.c[i]);
        vmax = std::max(vmax, potential.c[i]);
    }
    Parallel_Reduce::reduce_min(vmin);
    Parallel_Reduce::reduce_max(vmax);
    stoiter.emin_analytic = vmin;
    double kinetic_max = 0.0;
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ig = 0; ig < wfc_basis->npwk[ik]; ++ig)
        {
            const double kinetic = wfc_basis->getgk2(ik, ig) * wfc_basis->tpiba2;
            kinetic_max = std::max(kinetic_max, kinetic);
        }
    }
    Parallel_Reduce::reduce_max(kinetic_max);
    stoiter.emax_analytic = kinetic_max + vmax;

    // expose the deterministic eigenvalues to the range estimator
    stoiter.p_elec_ctx = pes;

    // part of KSDFT to get KS orbitals
    for (int ik = 0; ik < nks; ++ik)
    {
        ModuleBase::timer::start("StoHSolverPW", "solve_KS");
        op.update_k(ik);
        if (nbands > 0 && this->ks_run)
        {
            /// update psi pointer for each k point
            psi.fix_k(ik);
            /// template add precondition calculating here
            this->update_precondition(precondition, ik, this->wfc_basis->npwk[ik], pes->pot->get_vl_of_0());
            /// solve eigenvector and eigenvalue for H(k)
            double* p_eigenvalues = &(pes->ekb(ik, 0));
            this->hamiltSolvePsiK(op, psi, precondition, p_eigenvalues, nks);
        }

#ifdef __MPI
        if (nbands > 0 && !this->all_ks_run)
        {
            Parallel_Common::bcast_dev<T,Device>(&psi(ik, 0, 0), npwx * nbands, BP_WORLD, 0, &psi_cpu(ik, 0, 0));
            MPI_Bcast(&pes->ekb(ik, 0), nbands, MPI_DOUBLE, 0, BP_WORLD);
        }
#endif
        ModuleBase::timer::end("StoHSolverPW", "solve_KS");
        stoiter.orthog(ik, psi, stowf);
        stoiter.checkemm(ik, istep, iter, stowf, smearing_sigma, log); // check and reset emax & emin
    }

    for (int ik = 0; ik < pes->ekb.nr; ++ik)
    {
        for (int ib = 0; ib < pes->ekb.nc; ++ib)
        {
            *stoiter.p_hamilt_sto->emin = std::min(*stoiter.p_hamilt_sto->emin, pes->ekb(ik, ib));
            *stoiter.p_hamilt_sto->emax = std::max(*stoiter.p_hamilt_sto->emax, pes->ekb(ik, ib));
        }
    }
    Parallel_Reduce::reduce_min(*stoiter.p_hamilt_sto->emin);
    Parallel_Reduce::reduce_max(*stoiter.p_hamilt_sto->emax);

    this->output_iterInfo(log);

    // Check the moments at the actual expansion order before fitting the chemical
    // potential. Truncation error alone is not a reason to widen the interval.
    double dimension = 0.0;
    for (int ik = 0; ik < nks; ++ik)
    {
        dimension += wfc_basis->npwk[ik];
    }
    Parallel_Reduce::reduce_all(dimension);
    for (int attempt = 0; ; ++attempt)
    {
        for (int ik = 0; ik < nks; ++ik)
        {
            pHamilt->updateHk(ik);
            stoiter.calPn(ik, stowf);
        }
        const double growth = stoiter.polynomial_growth();
        if (growth <= 1.5)
        {
            break;
        }
        if (attempt >= 3)
        {
            ModuleBase::WARNING_QUIT("StoHSolverPW", "Polynomial growth persists inside the spectral bracket");
        }
        double lo = *stoiter.p_hamilt_sto->emin;
        double hi = *stoiter.p_hamilt_sto->emax;
        if (attempt == 2 || !std::isfinite(growth))
        {
            for (int ik = 0; ik < nks; ++ik)
            {
                const ModuleIO::NonlocalBounds nb = stoiter.p_hamilt_sto->spectral_bounds(ik);
                if (!nb.ok)
                {
                    ModuleBase::WARNING_QUIT("StoHSolverPW", "Nonlocal spectral bracket unavailable");
                }
                lo = std::min(lo, nb.lo);
                hi = std::max(hi, nb.hi);
            }
            Parallel_Reduce::reduce_min(lo);
            Parallel_Reduce::reduce_max(hi);
        }
        else
        {
            const int order = std::max(stoiter.p_che->norder - 1, 1);
            const double weight_scale = stoiter.method == 1 ? std::max(dimension, 1.0)
                                                          : std::sqrt(std::max(dimension, 1.0));
            const double amplitude = growth * weight_scale;
            const double factor = std::cosh(std::acosh(amplitude) / order);
            const double center = 0.5 * (lo + hi);
            const double half = 0.5 * (hi - lo);
            lo = center - factor * half;
            hi = center + factor * half;
        }
        *stoiter.p_hamilt_sto->emin = lo;
        *stoiter.p_hamilt_sto->emax = hi;
        log << " SDFT: polynomial growth " << growth << "; rebuilding moments on ["
            << lo << ", " << hi << "] Ry" << std::endl;
        // Every interval change is followed by calPn, including the final bracket.
    }
    stoiter.itermu(iter, pes);

    // prepare sqrt{f(\hat{H})}|\chi> to calculate density, force and stress
    stoiter.calHsqrtchi(stowf);

    // calculate eband = \sum_{ik,ib} w(ik)f(ik,ib)e_{ikib}, demet = -TS
    elecstate::ElecStatePW<T, Device>* pes_pw = static_cast<elecstate::ElecStatePW<T, Device>*>(pes);
    elecstate::calEBand(pes_pw->ekb,pes_pw->wg,pes_pw->f_en);
    if(!this->all_ks_run)
    {
        pes->f_en.eband /= this->bndpar;
    }
    stoiter.sum_stoeband(stowf, pes_pw, pHamilt, wfc_basis);
    
    

    // for nscf, skip charge
    if (skip_charge)
    {
        ModuleBase::timer::end("StoHSolverPW", "solve");
        return;
    }

    //(5) calculate new charge density
    // calculate KS rho.
    pes_pw->init_rho_data();
    if (nbands > 0)
    {
        pes_pw->psiToRho(psi);
    }
    // calculate stochastic rho
    stoiter.cal_storho(ucell, stowf, pes_pw,wfc_basis);

    // will do rho symmetry and energy calculation in esolver
    ModuleBase::timer::end("StoHSolverPW", "solve");
    return;
}

// template class StoHSolverPW<std::complex<float>, base_device::DEVICE_CPU>;
template class StoHSolverPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
// template class StoHSolverPW<std::complex<float>, base_device::DEVICE_GPU>;
template class StoHSolverPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
