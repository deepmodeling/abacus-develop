#include "source_lcao/setup_exx.h"

#ifdef __EXX
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_base/tool_quit.h"
#include "source_io/module_dm/write_dmr.h"
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif

template <typename TK>
Exx_NAO<TK>::Exx_NAO(){}

template <typename TK>
Exx_NAO<TK>::~Exx_NAO(){}


template <typename TK>
bool Exx_NAO<TK>::need_load_hexx(const Input_para& inp) const
{
#ifdef __EXX
    if (inp.init_exx != "file")
    {
        return false;
    }
    // After the file-loaded Hexx(R) has been consumed once, do not reload it on
    // subsequent ionic steps (MD/relax); the working Hexx(R) is recomputed instead.
    if (this->exd)
    {
        return !this->exd->restart_exx_done();
    }
    if (this->exc)
    {
        return !this->exc->restart_exx_done();
    }
#else
    (void)inp;
#endif
    return false;
}

template <typename TK>
void Exx_NAO<TK>::init(const UnitCell& ucell, Exx_Info& exx_info)
{
#ifdef __EXX
    // 1. currently this initialization must be put in constructor rather than `before_all_runners()`
    //  because the latter is not reused by ESolver_LCAO_TDDFT,
    //  which cause the failure of the subsequent procedure reused by ESolver_LCAO_TDDFT
    // 2. always construct but only initialize when if(cal_exx) is true
    //  because some members like two_level_step are used outside if(cal_exx)

    // The ABFS/JLE orbital-file lists are read from STRU into the UnitCell (and
    // broadcast with it). Copy them into the EXX info here, before Exx_LRI copies
    // info_ri below. This keeps the EXX-specific routing (which list feeds info_ri
    // vs info_opt_abfs) in the LCAO EXX layer, so source_cell stays decoupled.
    exx_info.info_ri.files_abfs = ucell.abfs_orbital_files;
    exx_info.info_opt_abfs.files_abfs = ucell.abfs_orbital_files;
    exx_info.info_opt_abfs.files_jles = ucell.jle_orbital_files;

    if (exx_info.info_ri.real_number)
    {
        this->exd = std::make_shared<Exx_LRI_Interface<TK, double>>(exx_info.info_ri, exx_info.info_global);
    }
    else
    {
        this->exc = std::make_shared<Exx_LRI_Interface<TK, std::complex<double>>>(exx_info.info_ri, exx_info.info_global);
    }
#endif
}

template <typename TK>
void Exx_NAO<TK>::before_runner(
        UnitCell& ucell, // unitcell
        K_Vectors &kv, // k points
        const LCAO_Orbitals &orb, // orbital info
        const Parallel_Orbitals &pv, // parallel orbitals
        const Input_para& inp,
        Exx_Info& exx_info)
{
#ifdef __EXX
    const bool use_gpu = inp.device_exx == "gpu";
    if (this->exd)
    {
        this->exd->set_gpu(use_gpu);
    }
    if (this->exc)
    {
        this->exc->set_gpu(use_gpu);
    }
#ifdef __CUDA
    const bool use_gpu_tables = inp.device == "gpu";
#else
    const bool use_gpu_tables = false;
#endif
    if (inp.calculation == "scf" || inp.calculation == "relax" || inp.calculation == "cell-relax"
        || inp.calculation == "md")
    {
        if (exx_info.info_global.cal_exx)
        {
            // Skip semilocal preconvergence when Hexx can be built from the initial DM or read from file.
            if (!exx_info.info_ri.has_initial_dm && !this->need_load_hexx(inp))
            {
                XC_Functional::set_xc_first_loop(ucell);
            }

            // initialize 2-center radial tables for EXX-LRI
            if (exx_info.info_ri.real_number)
            {
                this->exd->init(
                    MPI_COMM_WORLD,
                    ucell,
                    kv,
                    orb,
                    use_gpu_tables);
                this->exd->exx_before_all_runners(kv, ucell, pv.para_2d());
            }
            else
            {
                this->exc->init(
                    MPI_COMM_WORLD,
                    ucell,
                    kv,
                    orb,
                    use_gpu_tables);
                this->exc->exx_before_all_runners(kv, ucell, pv.para_2d());
            }
        }
    }
    else if (inp.calculation == "nscf" && inp.init_chg == "dmr")
    {
        // Check before initializing LibRI, which requires a nonzero BvK period.
        if (exx_info.info_global.cal_exx)
        {
            if (inp.nspin == 4)
            {
                ModuleBase::WARNING_QUIT("Exx_NAO", "EXX NSCF cannot reconstruct spinor exchange from real DM(R) "
                                                     "for nspin=4. Use saved EXX matrices and init_chg file.");
            }
            if (!kv.is_uniform_mp() || !ModuleIO::is_gamma_centered_kmesh(kv))
            {
                ModuleBase::WARNING_QUIT("Exx_NAO", "EXX NSCF from DM(R) requires a Gamma-centered uniform k mesh. "
                                                     "For band paths use saved EXX matrices and init_chg file.");
            }
            if (exx_info.info_ri.real_number)
            {
                this->exd->init(
                    MPI_COMM_WORLD,
                    ucell,
                    kv,
                    orb,
                    use_gpu_tables);
            }
            else
            {
                this->exc->init(
                    MPI_COMM_WORLD,
                    ucell,
                    kv,
                    orb,
                    use_gpu_tables);
            }
        }
    }

#endif
}

template <typename TK>
void Exx_NAO<TK>::before_scf(
        const UnitCell &ucell, // unitcell
        const K_Vectors &kv,
        const LCAO_Orbitals &orb, // orbital info
        const Parallel_Orbitals& pv,
        Charge_Mixing* p_chgmix,
        const int istep,
        const Input_para& inp,
        Exx_Info& exx_info)
{
#ifdef __EXX
#ifdef __CUDA
    const bool use_gpu_tables = inp.device == "gpu";
#else
    const bool use_gpu_tables = false;
#endif
    if (inp.calculation != "nscf")
    {
        // Coupled hybrid SCF mixes the initial density matrix from the first iteration.
        if (istep == 0 && inp.esolver_type != "tddft" && exx_info.info_ri.has_initial_dm &&
            !exx_info.info_global.separate_loop)
        {
            p_chgmix->close_kerker_gg0();
        }
        const bool update_symmetry = inp.calculation == "cell-relax"
                                     && istep > 0
                                     && ModuleSymmetry::Symmetry::symm_flag == 1;
        if (exx_info.info_ri.real_number)
        {
            this->exd->exx_beforescf(
                istep,
                kv,
                *p_chgmix,
                ucell,
                orb,
                pv.para_2d(),
                update_symmetry,
                use_gpu_tables);
        }
        else
        {
            this->exc->exx_beforescf(
                istep,
                kv,
                *p_chgmix,
                ucell,
                orb,
                pv.para_2d(),
                update_symmetry,
                use_gpu_tables);
        }
    }
    else
    {
        // do nothing
    }
#endif
}


template class Exx_NAO<double>;
template class Exx_NAO<std::complex<double>>;
