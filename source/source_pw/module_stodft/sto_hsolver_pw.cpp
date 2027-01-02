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
                                    const bool skip_charge,
                                    const std::function<void(hsolver::HSOperator<T, Device>&, int)>& initialize_k)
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
    const int nks = wfc_basis->nks;
    const bool streamed_ks = psi.get_nk() < nks;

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
        if (nbands > 0 && this->ks_run && streamed_ks)
        {
            // Initializing this k also selects H(k) on the same operator.
            initialize_k(op, ik);
        }
        else
        {
            op.update_k(ik);
        }
        if (nbands > 0)
        {
            // All band groups must agree on the physical k, even when they do not solve KS.
            psi.fix_k(ik);
            psi_cpu.fix_k(ik);
        }
        if (nbands > 0 && this->ks_run)
        {
            /// template add precondition calculating here
            this->update_precondition(precondition, ik, this->wfc_basis->npwk[ik], pes->pot->get_vl_of_0());
            /// solve eigenvector and eigenvalue for H(k)
            double* p_eigenvalues = &(pes->ekb(ik, 0));
            this->hamiltSolvePsiK(op, psi, precondition, p_eigenvalues, nks);
        }

#ifdef __MPI
        if (nbands > 0 && !this->all_ks_run)
        {
            Parallel_Common::bcast_dev<T,Device>(psi.get_pointer(), npwx * nbands, BP_WORLD, 0, psi_cpu.get_pointer());
            MPI_Bcast(&pes->ekb(ik, 0), nbands, MPI_DOUBLE, 0, BP_WORLD);
        }
#endif
        ModuleBase::timer::end("StoHSolverPW", "solve_KS");
        stoiter.orthog(ik, psi, stowf);
        stoiter.checkemm(ik, istep, iter, stowf); // check and reset emax & emin
    }

    this->output_iterInfo(log);

    for (int ik = 0; ik < nks; ik++)
    {
        // init k
        if (nks > 1)
        {
            pHamilt->updateHk(ik); // necessary , because emax and emin should be decided first
        }
        stoiter.calPn(ik, stowf);
    }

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
