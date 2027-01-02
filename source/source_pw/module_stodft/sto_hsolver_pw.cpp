#include "sto_hsolver_pw.h"

#include "source_base/global_function.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/elecstate_tools.h"
#include "source_hamilt/hamilt_hs_adapter.h"

#include <algorithm>
#include <limits>
#include "source_base/parallel_reduce.h"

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
                                    const bool skip_charge)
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
        const double lowest_ks = nbands > 0 ? pes->ekb(ik, 0) : std::numeric_limits<double>::infinity();
        const double highest_ks = nbands > 0 ? pes->ekb(ik, nbands - 1) : -std::numeric_limits<double>::infinity();
        stoiter.checkemm(ik, istep, iter, stowf, lowest_ks, highest_ks); // check and reset emax & emin
    }

    this->output_iterInfo(log);

    // All moments must use one normalization, including different k-points
    // and stochastic band groups. If any actual polynomial recurrence grows,
    // enlarge the common interval and recompute every moment from its input.
    double padding;
    do
    {
        padding = 0;
        for (int ik = 0; ik < nks; ++ik)
        {
            if (nks > 1) { pHamilt->updateHk(ik); }
            padding = std::max(padding, stoiter.calPn(ik, stowf));
        }
#ifdef __MPI
        Parallel_Reduce::reduce_max(padding);
#endif
        if (padding > 0)
        {
            *stoiter.p_hamilt_sto->emin -= padding;
            *stoiter.p_hamilt_sto->emax += padding;
            log << "New Emax Ry" << *stoiter.p_hamilt_sto->emax << " ; new Emin "
                << *stoiter.p_hamilt_sto->emin << " Ry (actual recurrence)" << std::endl;
        }
    } while (padding > 0);

    // iterate to get mu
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
