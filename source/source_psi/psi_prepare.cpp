#include "psi_prepare.h"

#include "source_base/global_variable.h"
#include "source_base/macros.h"
#include "source_base/memory_recorder.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_global.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/diago_iter_assist.h"
#include "source_io/module_parameter/parameter.h"
#include "source_psi/psi_init_atom_rand.h"
#include "source_psi/psi_init_atomic.h"
#include "source_psi/psi_init_file.h"
#include "source_psi/psi_init_nao.h"
#include "source_psi/psi_init_nao_random.h"
#include "source_psi/psi_init_random.h"

namespace psi
{

template <typename T, typename Device>
PSIPrepare<T, Device>::PSIPrepare(const std::string& init_wfc_in,
                                  const std::string& ks_solver_in,
                                  const std::string& basis_type_in,
                                  const int& rank_in,
                                  const UnitCell& ucell_in,
                                  const Structure_Factor& sf_in,
                                  const std::vector<int>& ik2iktot_in,
                                  const int& nkstot_in,
                                  const int& lmaxkb_in,
                                  const ModulePW::PW_Basis_K& pw_wfc_in)
    : ucell(ucell_in), sf(sf_in), lmaxkb(lmaxkb_in), pw_wfc(pw_wfc_in), rank(rank_in), ik2iktot_(ik2iktot_in),
      nkstot_(nkstot_in)
{
    this->init_wfc = init_wfc_in;
    this->ks_solver = ks_solver_in;
    this->basis_type = basis_type_in;
}

template <typename T, typename Device>
void PSIPrepare<T, Device>::prepare_init(const int& random_seed, const int istep)
{

    // under restriction of C++11, std::unique_ptr can not be allocate via std::make_unique
    // use new instead, but will cause asymmetric allocation and deallocation, in literal aspect
    ModuleBase::timer::start("PSIPrepare", "prepare_init");
    this->psi_initer.reset();
    if (this->init_wfc == "random")
    {
        this->psi_initer = std::unique_ptr<psi_base<T>>(new psi_init_random<T>());
        GlobalV::ofs_running << "\n Using RANDOM starting wave functions for all " << PARAM.inp.nbands << " bands\n";
    }
    else if (this->init_wfc == "file")
    {
        psi_init_file<T>* file_initer = new psi_init_file<T>();
        file_initer->prepare_params(PARAM.inp.nspin,
                                    PARAM.globalv.global_readin_dir,
                                    GlobalV::RANK_IN_POOL,
                                    GlobalV::NPROC_IN_POOL,
                                    this->nkstot_);
        this->psi_initer = std::unique_ptr<psi_base<T>>(file_initer);
        GlobalV::ofs_running << "\n Using FILE starting wave functions\n";
    }
    else if ((this->init_wfc.substr(0, 6) == "atomic") && (this->ucell.natomwfc == 0))
    {
        // The switch to random initialization still happens every ion step,
        // but the warning is printed only on the first step to avoid
        // spamming relax/cell-relax output with the same message.
        if (istep == 0)
        {
            std::cout << " WARNING: init_wfc = " + this->init_wfc
                             + " requires atomic pseudo wavefunctions(PP_PSWFC),\n but none available."
                               " Automatically switch to random initialization."
                      << std::endl;
            GlobalV::ofs_running
                << "\n WARNING:\n init_wfc = " + this->init_wfc
                       + " requires atomic pseudo wavefunctions(PP_PSWFC), but none available. \n"
                         " Automatically switch to random initialization.\n"
                         " Note: Random starting wavefunctions may slow down convergence.\n"
                         "      For faster convergence, consider using:\n"
                         "      1) A pseudopotential file that includes atomic wavefunctions (with PP_PSWFC), or\n"
                         "      2) Numerical atomic orbitals with 'init_wfc = nao' or 'nao+random' if available.\n"
                << std::endl;
        }
        GlobalV::ofs_running << "\n Using RANDOM starting wave functions for all " << PARAM.inp.nbands << " bands\n";
        this->psi_initer = std::unique_ptr<psi_base<T>>(new psi_init_random<T>());
    }
    else if (this->init_wfc == "atomic"
             || (this->init_wfc == "atomic+random" && this->ucell.natomwfc < PARAM.inp.nbands))
    {
        if (this->ucell.natomwfc < PARAM.inp.nbands)
        {
            int nrandom = PARAM.inp.nbands - this->ucell.natomwfc;
            GlobalV::ofs_running << "\n Using ATOMIC starting wave functions with " << this->ucell.natomwfc
                                 << " atomic orbitals"
                                 << " + " << nrandom << " random orbitals"
                                 << " (total " << PARAM.inp.nbands << " bands)\n";
        }
        else
        {
            GlobalV::ofs_running << "\n Using ATOMIC starting wave functions for all " << this->ucell.natomwfc
                                 << " atomic orbitals"
                                 << " (covers " << PARAM.inp.nbands << " bands)\n";
        }
        psi_init_atomic<T>* atomic_initer = new psi_init_atomic<T>();
        atomic_initer->prepare_params(PARAM.globalv.nqx,
                                      PARAM.globalv.dq,
                                      PARAM.inp.nspin,
                                      PARAM.globalv.domag,
                                      PARAM.globalv.domag_z,
                                      PARAM.inp.pseudo_mesh,
                                      this->lmaxkb);
        this->psi_initer = std::unique_ptr<psi_base<T>>(atomic_initer);
    }
    else if (this->init_wfc == "atomic+random")
    {
        psi_init_atomic_random<T>* atomic_rand_initer = new psi_init_atomic_random<T>();
        atomic_rand_initer->prepare_params(PARAM.globalv.nqx,
                                           PARAM.globalv.dq,
                                           PARAM.inp.nspin,
                                           PARAM.globalv.domag,
                                           PARAM.globalv.domag_z,
                                           PARAM.inp.pseudo_mesh,
                                           this->lmaxkb);
        this->psi_initer = std::unique_ptr<psi_base<T>>(atomic_rand_initer);
        GlobalV::ofs_running << "\n Using ATOMIC+RANDOM starting wave functions with " << this->ucell.natomwfc
                             << " atomic orbitals\n";
    }
    else if (this->init_wfc == "nao")
    {
        psi_init_nao<T>* nao_initer = new psi_init_nao<T>();
        nao_initer->prepare_params(PARAM.globalv.nqx, PARAM.globalv.dq, PARAM.inp.nspin, PARAM.inp.orbital_dir);
        this->psi_initer = std::unique_ptr<psi_base<T>>(nao_initer);
        GlobalV::ofs_running << "\n Using NAO starting wave functions\n";
    }
    else if (this->init_wfc == "nao+random")
    {
        psi_init_nao_random<T>* nao_rand_initer = new psi_init_nao_random<T>();
        nao_rand_initer->prepare_params(PARAM.globalv.nqx, PARAM.globalv.dq, PARAM.inp.nspin, PARAM.inp.orbital_dir);
        this->psi_initer = std::unique_ptr<psi_base<T>>(nao_rand_initer);
        GlobalV::ofs_running << "\n Using NAO+RANDOM starting wave functions\n";
    }
    else
    {
        ModuleBase::WARNING_QUIT("PSIInit::prepare_init", "for new psi initializer, init_wfc type not supported");
    }

    this->psi_initer
        ->initialize(&sf, &pw_wfc, &ucell, ik2iktot_, random_seed, rank, PARAM.globalv.npol, PARAM.inp.nbands);
    this->psi_initer->tabulate();

    ModuleBase::timer::end("PSIPrepare", "prepare_init");
}

template <typename T, typename Device>
void PSIPrepare<T, Device>::initialize_psi(Psi<std::complex<double>>* psi,
                                           psi::Psi<T, Device>* kspw_psi,
                                           hamilt::Hamilt<T, Device>* p_hamilt,
                                           std::ofstream& ofs_running)
{
    hamilt::HamiltHSOperator<T, Device> op(p_hamilt, &this->pw_wfc);
    this->initialize_psi(psi, kspw_psi, op, 0, this->pw_wfc.nks);
}

template <typename T, typename Device>
void PSIPrepare<T, Device>::initialize_psi(Psi<std::complex<double>>* psi,
                                           psi::Psi<T, Device>* kspw_psi,
                                           hsolver::HSOperator<T, Device>& op,
                                           int first_k,
                                           int end_k)
{
    if (kspw_psi->get_nbands() == 0 || (!PARAM.globalv.ks_run))
    {
        return;
    }
    if (this->basis_type == "lcao_in_pw")
    {
        return;
    }
    ModuleBase::timer::start("PSIPrepare", "initialize_psi");

    const int nbands_start = this->psi_initer->nbands_start();
    const int nbands_l = psi->get_nbands();
    const int nbasis = psi->get_nbasis();
    const bool not_equal = (nbands_start != nbands_l);
#ifdef __MPI
    const hsolver::diag_comm_info diag_comm(POOL_WORLD, GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL);
#else
    const hsolver::diag_comm_info diag_comm(0, 1);
#endif

    Psi<T>* psi_cpu = reinterpret_cast<psi::Psi<T>*>(psi);
    Psi<T, Device>* psi_device = kspw_psi;

    bool fill = PARAM.inp.ks_solver != "bpcg" || GlobalV::MY_BNDGROUP == 0;
    if (fill)
    {
        if (not_equal)
        {
            psi_cpu = new Psi<T>(1, nbands_start, nbasis, nbasis, true);
            psi_device = PARAM.inp.device == "gpu" ? new psi::Psi<T, Device>(psi_cpu[0])
                                                   : reinterpret_cast<psi::Psi<T, Device>*>(psi_cpu);
        }
        else if (PARAM.inp.precision == "single")
        {
            if (PARAM.inp.device == "cpu")
            {
                psi_cpu = reinterpret_cast<psi::Psi<T>*>(kspw_psi);
                psi_device = kspw_psi;
            }
            else
            {
                psi_cpu = new Psi<T>(1, nbands_start, nbasis, nbasis, true);
                psi_device = kspw_psi;
            }
        }
    }

    // The physical k-point range is independent of the allocated Psi slots.
    for (int ik = first_k; ik < end_k; ++ik)
    {
        if (PARAM.inp.use_k_continuity && ik > 0)
            continue;
        //! Fix the wavefunction to initialize at given kpoint
        psi->fix_k(ik);
        kspw_psi->fix_k(ik);

        //! Update Hamiltonian from other kpoint to the given one
        op.update_k(ik);
        if (fill)
        {
            //! initialize psi_cpu
            this->psi_initer->init_psig(psi_cpu->get_pointer(), ik);
            if (psi_device->get_pointer() != psi_cpu->get_pointer())
            {
                syncmem_h2d_op()(psi_device->get_pointer(), psi_cpu->get_pointer(), nbands_start * nbasis);
            }

            if (this->ks_solver == "cg")
            {
                std::vector<typename GetTypeReal<T>::type> etatom(nbands_start, 0.0);
                if (not_equal)
                {
                    // for diagH_subspace_init, psi_device->get_pointer() and kspw_psi->get_pointer() should be
                    // different
                    hsolver::DiagoIterAssist<T, Device>::diag_subspace_init(op,
                                                                            psi_device->get_pointer(),
                                                                            nbands_start,
                                                                            nbasis,
                                                                            *(kspw_psi),
                                                                            etatom.data(),
                                                                            this->basis_type,
                                                                            PARAM.inp.calculation,
                                                                            diag_comm);
                }
                else
                {
                    // for diagH_subspace, psi_device->get_pointer() and kspw_psi->get_pointer() can be the same
                    hsolver::DiagoIterAssist<T, Device>::diag_subspace(op,
                                                                       *psi_device,
                                                                       *kspw_psi,
                                                                       etatom.data(),
                                                                       diag_comm,
                                                                       nbands_start);
                }
            }
            else // dav, bpcg
            {
                if (psi_device->get_pointer() != kspw_psi->get_pointer())
                {
                    syncmem_complex_op()(kspw_psi->get_pointer(), psi_device->get_pointer(), nbands_l * nbasis);
                }
            }
        }
#ifdef __MPI
        if (PARAM.inp.ks_solver == "bpcg" && PARAM.inp.bndpar > 1)
        {
            std::vector<int> sendcounts(PARAM.inp.bndpar);
            std::vector<int> displs(PARAM.inp.bndpar);
            MPI_Allgather(&nbands_l, 1, MPI_INT, sendcounts.data(), 1, MPI_INT, BP_WORLD);
            displs[0] = 0;
            sendcounts[0] *= nbasis;
            for (int i = 1; i < PARAM.inp.bndpar; i++)
            {
                sendcounts[i] *= nbasis;
                displs[i] = displs[i - 1] + sendcounts[i - 1];
            }
            if (GlobalV::MY_BNDGROUP == 0)
            {
                for (int ip = 1; ip < PARAM.inp.bndpar; ++ip)
                {
                    Parallel_Common::send_data(psi_cpu->get_pointer() + displs[ip], sendcounts[ip], ip, 0, BP_WORLD);
                }
            }
            else
            {
                MPI_Status status;
                Parallel_Common::recv_dev<T, Device>(kspw_psi->get_pointer(),
                                                     nbands_l * nbasis,
                                                     0,
                                                     0,
                                                     BP_WORLD,
                                                     &status);
            }
        }
#endif
    } // end k-point loop

    if (fill)
    {
        if (not_equal)
        {
            delete psi_cpu;
            if (PARAM.inp.device == "gpu")
            {
                delete psi_device;
            }
        }
        else if (PARAM.inp.precision == "single" && PARAM.inp.device == "gpu")
        {
            delete psi_cpu;
        }
    }

    ModuleBase::timer::end("PSIPrepare", "initialize_psi");
}

template <typename T, typename Device>
void PSIPrepare<T, Device>::initialize_lcao_in_pw(Psi<T>* psi_local, std::ofstream& ofs_running)
{
    ofs_running << " START WAVEFUNCTION: LCAO_IN_PW, psi initialization skipped " << std::endl;
    assert(this->psi_initer->method() == "nao");
    for (int ik = 0; ik < this->pw_wfc.nks; ik++)
    {
        psi_local->fix_k(ik);
        this->psi_initer->init_psig(psi_local->get_pointer(), ik);
    }
}

void allocate_psi(Psi<std::complex<double>>*& psi,
                  const int& nks,
                  const std::vector<int>& ngk,
                  const int& nbands,
                  const int& npwx)
{
    assert(npwx > 0);
    assert(nks > 0);
    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "npwx", npwx);

    delete psi;
    int nks2 = nks;
    const Input_para& inp = PARAM.inp;
    // Streaming is possible once the stochastic projections at a k point have been
    // formed. These existing postprocessors, however, consume the solved KS
    // orbitals of all k points (static onsite projections are enabled by a
    // positive onsite_radius in SDFT).
    const bool retain_all_k = inp.esolver_type == "sdft" && nbands > 0
                              && (inp.cal_cond || inp.cal_force || inp.cal_stress || inp.towannier90
                                  || inp.berry_phase || inp.onsite_radius > 0 || inp.sc_mag_switch
                                  || (inp.out_wfc_pw != 0 && inp.bndpar == 1));
    if (inp.calculation == "nscf" && inp.mem_saver == 1 && !retain_all_k)
    {
        nks2 = 1;
    }
    psi = new psi::Psi<std::complex<double>>(nks2, nbands, npwx * PARAM.globalv.npol, ngk, true);
    const size_t memory_cost = sizeof(std::complex<double>) * nks2 * nbands * (PARAM.globalv.npol * npwx);
    std::cout << " MEMORY FOR PSI (MB)  : " << static_cast<double>(memory_cost) / 1024.0 / 1024.0 << std::endl;
    ModuleBase::Memory::record("Psi_PW", memory_cost);
}

template class PSIPrepare<std::complex<float>, base_device::DEVICE_CPU>;
template class PSIPrepare<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class PSIPrepare<std::complex<float>, base_device::DEVICE_GPU>;
template class PSIPrepare<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace psi
