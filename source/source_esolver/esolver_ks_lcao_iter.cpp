#include "esolver_ks_lcao.h"

#include "source_base/global_variable.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/timer_wrapper.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_estate/module_charge/chg_dmr.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/module_dm/dm_routine.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hsolver/hsolver_lcao.h"
#include "source_io/module_ctrl/ctrl_iter_lcao.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/module_deltaspin/deltaspin_lcao.h"
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_lcao/module_operator_lcao/tb09_augmentation.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_lcao/setup_dftu_lcao.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif

#include <complex>
#include <iostream>

namespace ModuleESolver
{

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::iter_init(UnitCell &ucell, const int istep, const int iter)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "iter_init");

    // call iter_init() of ESolver_KS
    ESolver_KS::iter_init(ucell, istep, iter);

    const int iter_limit = this->scf_iter_limit(istep);
    const int nnr = this->dmat.dm->get_dmr_ptr(1)->get_nnr();
    module_charge::chgmixing_ks_lcao(iter, iter_limit, this->p_chgmix, *this->dftu_, nnr, *this->inp_);

    if (iter == 1)
    {
        this->gint_precision_controller_.set_mode(this->inp_->gint_precision);
        this->gint_precision_controller_.reset_for_new_scf();
        this->gint_info_->set_exec_precision(this->gint_precision_controller_.current_precision());
        if (this->inp_->gint_precision == "mix")
        {
            GlobalV::ofs_running << "\n >> Gint mixed-precision mode: starting SCF with fp32"
                                 << " (will switch to fp64 when drho is small enough)" << std::endl;
            std::cout << " >> NOTICE: Gint grid-integration starts with fp32 (mixed-precision mode)" << std::endl;
        }
        else if (this->inp_->gint_precision == "single")
        {
            GlobalV::ofs_running << "\n >> Gint single-precision mode: using fp32 throughout SCF" << std::endl;
            std::cout << " >> NOTICE: Gint grid-integration uses fp32 throughout SCF (single-precision mode)"
                      << std::endl;
        }
    }

    if (!XC_Functional::is_tb09())
    {
        this->pelec->f_en.deband_harris = this->pelec->cal_delta_eband(ucell);
    }

    if (istep == 0 && this->inp_->init_wfc == "file")
    {
        int exx_two_level_step = 0;
#ifdef __EXX
        if (exx_info_.info_global.cal_exx)
        {
            // init_dm initializes the density only in the first iteration of the first outer EXX loop.
            exx_two_level_step =
                exx_info_.info_ri.real_number ? this->exx_nao.exd->two_level_step : this->exx_nao.exc->two_level_step;
        }
#endif
        module_dm::Init_DM_Config init_dm_cfg;
        init_dm_cfg.esolver_type = this->inp_->esolver_type;
        TD_info *td_info = this->get_td_info();
        init_dm_cfg.td_stype = td_info != nullptr ? td_info->field().gauge() : 0;
        init_dm_cfg.nspin = this->inp_->nspin;
        init_dm_cfg.nelec = this->inp_->nelec;
        init_dm_cfg.td_phase_hybrid =
            (init_dm_cfg.td_stype == 2 && init_dm_cfg.esolver_type != "tddft") ? &td_info->get_phase_hybrid() : nullptr;
        init_dm_cfg.td_cart_At = (init_dm_cfg.td_stype == 2 && init_dm_cfg.esolver_type != "tddft")
                                     ? td_info->endpoint_A()
                                     : ModuleBase::Vector3<double>();
        init_dm_cfg.dm2rho_func = &LCAO_domain::dm2rho;
        module_dm::init_dm<TK>(
            ucell, this->pelec, this->dmat, this->psi, this->chr, this->pv, iter, exx_two_level_step, init_dm_cfg);
    }

#ifdef __EXX
    // calculate exact-exchange
    if (this->inp_->calculation != "nscf")
    {
        if (exx_info_.info_ri.real_number)
        {
            this->exx_nao.exd->exx_eachiterinit(istep, ucell, *this->dmat.dm, this->kv, this->pv, iter, *this->pelec);
        }
        else
        {
            this->exx_nao.exc->exx_eachiterinit(istep, ucell, *this->dmat.dm, this->kv, this->pv, iter, *this->pelec);
        }
    }
#endif

    init_dftu_lcao(this->inp_->dft_plus_u, this->dftu_.get(), ucell, this->chr.rho, this->pw_rho->nrxx, &this->orb_);

#ifdef __MLALGO
    // Mark the DeePKS Hamiltonian correction for recalculation from the updated density matrix.
    this->deepks.ld.set_hr_cal(true);

    // HR in HamiltLCAO should be recalculated
    if (this->inp_->deepks_scf)
    {
        this->p_hamilt->refresh();
    }
#endif

    if (this->inp_->vl_in_h)
    {
        // Mark the real-space Hamiltonian for recalculation.
        this->p_hamilt->refresh();
    }

    // save density matrix DMR for mixing
    if (this->inp_->mixing_restart > 0 && this->inp_->mixing_dmr && this->p_chgmix->mixing_restart_count > 0)
    {
        this->dmat.dm->save_dmr();
    }
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::hamilt2rho_single(
    UnitCell &ucell,
    int istep,
    int iter,
    double ethr)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "hamilt2rho_single");

    // 1) reset band energy and smearing correction
    this->pelec->f_en.eband = 0.0;
    this->pelec->f_en.demet = 0.0;
    const bool skip_charge = this->inp_->calculation == "nscf";

    // 2) run the inner lambda loop to constrain atomic moments with the DeltaSpin method
    bool skip_solve = false;
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<TK> &sc = spinconstrain::SpinConstrain<TK>::getScInstance();
        if (this->inp_->sc_lambda_strategy == "linear_scan")
        {
            sc.run_lambda_linear_scan(iter - 1, GlobalV::ofs_running);
            skip_solve = true;
        }
        else if (!sc.mag_converged() && this->drho > 0 && this->drho < this->inp_->sc_scf_thr)
        {
            sc.run_lambda_loop(iter - 1, true, GlobalV::ofs_running);
            this->ds_rms_ = sc.get_last_rms_error();
            sc.set_mag_converged(true);
            skip_solve = true;
        }
        else if (sc.mag_converged())
        {
            sc.run_lambda_loop(iter - 1, true, GlobalV::ofs_running);
            this->ds_rms_ = sc.get_last_rms_error();
            skip_solve = true;
        }
    }

    // 3) run HSolver
    if (!skip_solve)
    {
        hsolver::HSolverLCAO<TK> hsolver_lcao_obj(
            &(this->pv), this->inp_->ks_solver, PARAM.globalv.kpar_lcao, PARAM.globalv.nlocal, this->inp_->nbands,
            this->inp_->nelec, this->inp_->device == "gpu", GlobalV::NPROC, GlobalV::MY_RANK, this->inp_->lcao_sk_cut);
        // the eigensolvers only ever ask the Hamiltonian for H(k) and S(k)
        hamilt::HamiltHSMatrix<TK> hs(static_cast<hamilt::Hamilt<TK> *>(this->p_hamilt));
        hsolver_lcao_obj.solve(
            hs, this->psi[0], this->pelec, *this->dmat.dm, this->chr, this->inp_->nspin, ucell.omega, skip_charge,
            &LCAO_domain::dm2rho);
    }
    else
    {
        // Lambda loop updated the density matrix (DM) but not the real-space charge density.
        // HSolver was skipped, so we need to sync rho from DM manually.
        LCAO_domain::dm2rho(
            this->dmat.dm->get_dmr_vec(), this->inp_->nspin, &this->chr, this->inp_->nelec, ucell.omega, false);
    }

    // 4) EXX
#ifdef __EXX
    if (this->inp_->calculation != "nscf")
    {
        if (exx_info_.info_ri.real_number)
        {
            this->exx_nao.exd->exx_hamilt2rho(*this->pelec, this->pv, iter);
        }
        else
        {
            this->exx_nao.exc->exx_hamilt2rho(*this->pelec, this->pv, iter);
        }
    }
    else if (exx_info_.info_global.cal_exx)
    {
        // For nscf, Hexx and Eexx have been computed in OperatorEXX constructor.
        // Sync the energy to f_en.exx so that the output prints the correct E_exx.
        if (exx_info_.info_ri.real_number)
        {
            this->pelec->set_exx(
                this->exx_nao.exd->get_Eexx(), exx_info_.info_global.cal_exx, exx_info_.info_global.hybrid_alpha);
        }
        else
        {
            this->pelec->set_exx(
                this->exx_nao.exc->get_Eexx(), exx_info_.info_global.cal_exx, exx_info_.info_global.hybrid_alpha);
        }
    }
#endif

    // 5) symmetrize the charge density
    module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rho, ucell.symm);

    // 6) calculate delta energy
    if (!XC_Functional::is_tb09())
    {
        this->pelec->f_en.deband = this->pelec->cal_delta_eband(ucell);
    }
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "iter_finish");

    if (XC_Functional::is_tb09() && this->inp_->calculation == "nscf")
    {
        const char *source = this->inp_->init_chg == "file" ? "charge and kinetic-energy densities" : "density matrix";
        std::cout << " TB09 NSCF diagonalization completed with the frozen " << source << ".\n";
        return;
    }

    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::iter_finish", "p_hamilt does not exist");
    }

    const std::vector<std::vector<TK>> &dm_vec = this->dmat.dm->get_dmk_vec();

    // 1) calculate the local occupation number matrix and energy correction in DFT+U
    const int iter_limit = this->scf_iter_limit(istep);
    const DFTU_BASE::OccmatOutputCfg occmat_cfg{this->inp_->out_freq_ion, this->inp_->out_freq_elec, iter_limit,
        this->inp_->out_occ_mat, this->inp_->dft_plus_u, this->inp_->out_app_flag};
    // Read globalv values once into locals so the repeated DFT+U call sites
    // below do not each re-enter the global dependency surface.
    const std::string &global_out_dir = PARAM.globalv.global_out_dir;
    const bool gamma_only_local = PARAM.globalv.gamma_only_local;
    finish_dftu_lcao<TK>(
        conv_esolver, this->inp_->dft_plus_u, this->dftu_.get(), ucell, dm_vec, this->kv,
        this->p_chgmix->get_mixing_beta(), hamilt_lcao, this->inp_->nspin, gamma_only_local);

    // mohan add 2025-11: push DFT+U energy from Plus_U_Base to ElecState.
    // Covers both dft_plus_u==1 (new method, energy accumulated by DFTU_onsite::contributeHR
    // via cal_pot_onsite) and dft_plus_u==2 (old method, energy from cal_energy_correction).
    if (this->inp_->dft_plus_u)
    {
        this->pelec->set_dftu_energy(this->dftu_->get_energy());
    }

    // 2) for DeePKS, update the density matrix and energy corrections
    this->deepks.delta_e(ucell, this->kv, this->orb_, this->pv, this->gd, dm_vec, this->pelec->f_en, *this->inp_);

    // 3) for DeltaSpin, calculate atomic magnetic moments
    cal_mi_lcao_wrapper<TK>(iter, *this->inp_);
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<TK> &sc = spinconstrain::SpinConstrain<TK>::getScInstance();
        const double escon = sc.cal_escon();
        this->pelec->set_spin_constrain_energy(escon);
    }

    if (XC_Functional::is_tb09())
    {
        const Input_para &inp = *this->inp_;
        const System_para &system = PARAM.globalv;
        const bool one_center = TB09::has_one_center(inp.tb09_augmentation);
        Charge_Mixing &charge_mixing = *this->p_chgmix;
        hamilt::TB09Augmentation *augmentation_with_shared_history = nullptr;
        if (one_center)
        {
            augmentation_with_shared_history =
                hamilt_lcao->prepare_tb09_density_mixing(*this->dmat.dm, charge_mixing.get_mixing_config());
        }
        const int history_size = charge_mixing.charge_history_length();

        module_charge::ScfMixingCtx ctx;
        ctx.iter_limit = iter_limit;
        ctx.hsolver_error = this->hsolver_error;
        ctx.scf_thr = this->scf_thr;
        ctx.scf_ene_thr = this->scf_ene_thr;
        ctx.converged_u = true;
        ctx.ks_run = system.ks_run;
        ctx.model_changed =
            module_charge::update_pot_model(iter, this->drho, this->kv, *this->pelec->pot, &charge_mixing);
        ctx.drho = this->drho;
        ctx.oscillate_esolver = this->oscillate_esolver;
        ctx.conv_esolver = conv_esolver;

        if (system.two_fermi)
        {
            this->pelec->cal_bandgap_updw();
        }
        else
        {
            this->pelec->cal_bandgap();
        }
        const bool output = iter % inp.out_freq_elec == 0 || iter == iter_limit;
        const bool defer_output = this->defer_iter_output(istep);
        if (!defer_output && (output || conv_esolver))
        {
            this->write_iter_bands();
        }
        ucell.magnet.compute_mag(
            ucell.omega, this->chr.nrxx, this->chr.nxyz, this->chr.rho, inp.nspin, system.two_fermi, inp.nelec,
            this->pelec->nelec_spin.data());

        const double dkin =
            module_charge::chgmixing_tb09(iter, ucell, this->pelec, this->chr, &charge_mixing, ctx, inp);
        this->drho = ctx.drho;
        this->oscillate_esolver = ctx.oscillate_esolver;
        conv_esolver = ctx.conv_esolver;
        if (augmentation_with_shared_history != nullptr)
        {
            augmentation_with_shared_history->mix_collinear_density(charge_mixing, history_size);
        }
        if (!conv_esolver && !this->oscillate_esolver && iter < iter_limit)
        {
            this->pelec->pot->update_from_charge(&this->chr, &ucell);
        }
        if (!defer_output && (output || conv_esolver) && inp.out_chg[0] != -1)
        {
            const bool write_tau = XC_Functional::get_ked_flag();
            const bool writer_pool = GlobalV::MY_POOL == 0;
            const bool log_write = (conv_esolver || iter == iter_limit) && GlobalV::MY_RANK == 0;
            const Parallel::ParaWorld pw_world = Parallel::make_pw_world();
            module_charge::write_density_restart(
                &this->chr, this->pw_rhod, ucell.GT, system.global_out_dir, inp.suffix, inp.nspin, system.gamma_only_pw,
                write_tau, writer_pool, pw_world, log_write, &GlobalV::ofs_warning, &GlobalV::ofs_running);
        }

        const double duration = ModuleBase::get_duration(iter_time, ModuleBase::get_time());
        std::cout << " TB09 ITER " << iter << "  DRHO " << this->drho << "  DKIN " << dkin;
        if (one_center)
        {
            std::cout << "  DPROJ " << this->chr.tb09_projector_residual;
        }
        std::cout << "  TIME(s) " << duration << '\n';
    }
    else
    {
        ESolver_KS::iter_finish(ucell, istep, iter, conv_esolver);
    }

    // overwrite occ_mat.txt with the latest occupation matrix and the
    // actual charge-density residual computed by the iteration completion above.
    const DFTU_BASE::OccmatStepInfo occmat_step{istep, iter, this->scf_thr, this->drho};
    const DFTU_BASE::OccmatSocLayout occmat_soc_layout = DFTU_BASE::lcao_soc_layout(this->inp_->dft_plus_u);
    DFTU_BASE::write_latest_occmat(*this->dftu_, ucell, global_out_dir, occmat_step, occmat_cfg, occmat_soc_layout);

    // append the current SCF-iteration section to occ_matg{#}.txt
    // LCAO computes the occupation matrix in every electronic iteration, so
    // the snapshot always carries a real matrix.
    DFTU_BASE::append_ion_step_snapshot(
        *this->dftu_, ucell, global_out_dir, occmat_step, conv_esolver, true, occmat_cfg, occmat_soc_layout);

    const bool precision_switched = this->gint_precision_controller_.update_after_iteration(this->drho, this->scf_thr);
    this->gint_info_->set_exec_precision(this->gint_precision_controller_.current_precision());
    if (precision_switched)
    {
        GlobalV::ofs_running << "\n >> Gint precision switched: fp32 -> fp64 (drho = " << this->drho << ")"
                             << std::endl;
        std::cout << " >> NOTICE: Gint grid-integration precision switched from fp32 to fp64" << std::endl;
    }

    // Mix the density matrix after a mixing restart when mixing_dmr is enabled,
    // except at convergence or the maximum iteration count.
    if (iter != iter_limit && !conv_esolver)
    {
        if (this->inp_->mixing_restart > 0 && this->p_chgmix->mixing_restart_count > 0 && this->inp_->mixing_dmr)
        {
            // Extract the contiguous per-spin DMR buffers expected by the
            // stateless mixing kernel.
            const std::vector<hamilt::HContainer<double> *> &dmr_containers = this->dmat.dm->get_dmr_vec();
            const std::vector<std::vector<double>> &dmr_save = this->dmat.dm->get_dmr_save();
            std::vector<double *> dmr_out;
            std::vector<const double *> dmr_in;
            for (std::size_t is = 0; is < dmr_containers.size(); ++is)
            {
                dmr_out.push_back(dmr_containers[is]->get_wrapper());
                dmr_in.push_back(dmr_save[is].data());
            }
            module_charge::mix_dmr(
                dmr_out, dmr_in, dmr_containers[0]->get_nnr(), this->p_chgmix->get_mixing(),
                this->p_chgmix->get_dmr_mdata(), this->p_chgmix->get_mixing_config());
        }
    }

    // control the output related to the finished iteration
    ModuleIO::ctrl_iter_lcao<TK, TR>(
        ucell, *this->inp_, this->kv, this->pelec, *this->dmat.dm, this->pv, this->gd, this->psi, this->chr,
        this->p_chgmix, hamilt_lcao, this->orb_, this->deepks, this->exx_nao, this->exx_info_, iter, istep,
        conv_esolver, this->scf_ene_thr);
}

template void ESolver_KS_LCAO<double, double>::iter_init(UnitCell &, int, int);
template void ESolver_KS_LCAO<std::complex<double>, double>::iter_init(UnitCell &, int, int);
template void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::iter_init(UnitCell &, int, int);

template void ESolver_KS_LCAO<double, double>::hamilt2rho_single(
    UnitCell &,
    int,
    int,
    double);
template void ESolver_KS_LCAO<std::complex<double>, double>::hamilt2rho_single(
    UnitCell &,
    int,
    int,
    double);
template void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::hamilt2rho_single(
    UnitCell &,
    int,
    int,
    double);

template void ESolver_KS_LCAO<double, double>::iter_finish(
    UnitCell &,
    int,
    int &,
    bool &);
template void ESolver_KS_LCAO<std::complex<double>, double>::iter_finish(
    UnitCell &,
    int,
    int &,
    bool &);
template void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::iter_finish(
    UnitCell &,
    int,
    int &,
    bool &);
} // namespace ModuleESolver
