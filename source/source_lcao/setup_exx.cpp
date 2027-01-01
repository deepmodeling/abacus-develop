#include "source_lcao/setup_exx.h"

#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_hamilt/module_xc/xc_functional.h"
#ifdef __EXX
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
#ifdef __MPI
    if (inp.exx_method == "rirs")
    {
        // INPUT cannot resolve the default functional until the pseudopotentials are read.
        const std::string& xc_name = ucell.atoms[0].ncpp.xc_func;
        if (!rirs_screened(xc_name))
        {
            ModuleBase::WARNING_QUIT("RI-RS",
                                     "Select a screened hybrid such as dft_functional hse or use exx_method libri.");
        }
        if (inp.dft_functional == "default" && !is_hse06(xc_name))
        {
            ModuleBase::WARNING_QUIT("RI-RS", "Set dft_functional cwp22 explicitly to use its exchange parameters.");
        }
        const std::string& fraction = inp.exx_erfc_alpha.front();
        const std::string& omega = inp.exx_erfc_omega.front();
        const double exx_frac = std::stod(fraction);
        const double omega_invbohr = std::stod(omega);
        XC_Functional::set_hybrid_alpha(exx_frac);
        XC_Functional::set_hse_omega(omega_invbohr);
        XC_Functional::set_xc_first_loop(ucell);
        return;
    }
#endif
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
        // init exx integration tables for Cs/Vs, but not use symmetry for nscf
        if (exx_info.info_global.cal_exx)
        {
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
#ifdef __MPI
    if (inp.exx_method == "rirs")
    {
        rirs_exx.reset();
        XC_Functional::set_xc_first_loop(ucell);
        const Parallel_Blkcyclic& distribution = pv.para_2d();
        rirs_exx.reset(new rirs::Exchange<TK>(ucell, kv, orb, distribution, inp));
        return;
    }
#endif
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
