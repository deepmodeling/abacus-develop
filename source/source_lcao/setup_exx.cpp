#include "source_lcao/setup_exx.h"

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
#if defined(__CUDA) && defined(__MPI)
    if (inp.exx_method == "rirs")
    {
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
            if (inp.init_wfc != "file")
            { // if init_wfc==file, directly enter the EXX loop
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
#if defined(__CUDA) && defined(__MPI)
    if (inp.exx_method == "rirs")
    {
        real_space.reset();
        XC_Functional::set_xc_first_loop(ucell);
        const Parallel_Blkcyclic& distribution = pv.para_2d();
        real_space.reset(new rirs::Exchange<TK>(ucell, kv, orb, distribution, inp));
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


template <typename TK>
int Exx_NAO<TK>::outer_step() const
{
#if defined(__CUDA) && defined(__MPI)
    if (real_space) return real_space->step();
#endif
#ifdef __EXX
    if (exd) return exd->two_level_step;
    if (exc) return exc->two_level_step;
#endif
    return 0;
}

template <typename TK>
void Exx_NAO<TK>::iter_init(int istep, const UnitCell& cell, const module_dm::DensityMatrix<TK, double>& dm,
                            const K_Vectors& kv, const Parallel_Orbitals& pv, int iter, const elecstate::ElecState& state)
{
#if defined(__CUDA) && defined(__MPI)
    if (real_space) real_space->iter_init(dm.get_dmk_vec());
#endif
#ifdef __EXX
    if (exd) exd->exx_eachiterinit(istep, cell, dm, kv, pv, iter, state);
    if (exc) exc->exx_eachiterinit(istep, cell, dm, kv, pv, iter, state);
#endif
}

template <typename TK>
void Exx_NAO<TK>::set_energy(elecstate::ElecState& state, const Parallel_Orbitals& pv, int iter,
                             bool nscf, const General_Exx_Info& info)
{
#if defined(__CUDA) && defined(__MPI)
    if (real_space) state.f_en.exx = real_space->energy();
#endif
#ifdef __EXX
    if (!nscf)
    {
        if (exd) exd->exx_hamilt2rho(state, pv, iter);
        if (exc) exc->exx_hamilt2rho(state, pv, iter);
    }
    else if (info.cal_exx)
    {
        if (exd) state.set_exx(exd->get_Eexx(), true, info.hybrid_alpha);
        if (exc) state.set_exx(exc->get_Eexx(), true, info.hybrid_alpha);
    }
#endif
}

template class Exx_NAO<double>;
template class Exx_NAO<std::complex<double>>;
