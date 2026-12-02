#include "esolver_ks_pw.h"
#include "source_estate/module_charge/chg_drho.h"
#include "source_pw/module_pwdft/dftu_pw.h"
#include "source_pw/module_pwdft/pw_hybrid_nscf.h"

#include "source_estate/elecstate_pw.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hsolver/diago_iter_assist.h"
#include "source_hsolver/diago_params.h"
#include "source_hsolver/hsolver_pw.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/force_pw.h"
#include "source_pw/module_pwdft/hamilt_pw.h"
#include "source_pw/module_pwdft/stress_pw.h"

#ifdef __DSP
#include "source_base/kernels/dsp/dsp_connector.h"
#endif

#include "source_estate/module_charge/chg_routine.h"  // use charge mixing, mohan add 20251006
#include "source_estate/setup_estate_pw.h"            // mohan add 20251005
#include "source_hamilt/module_xc/general_exx_info.h" // for General_Exx_Info type used via general_exx_info_
#include "source_io/module_ctrl/ctrl_output_pw.h"     // mohan add 20250927
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_pw/module_pwdft/deltaspin_pw.h" // mohan add 20250309
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"   // append_ion_step_snapshot
#include "source_pw/module_pwdft/setup_dftu_pw.h"  // mohan add 20250309
#include "source_pw/module_pwdft/setup_pot.h"      // mohan add 20250929
#include "source_pw/module_pwdft/update_cell_pw.h" // mohan add 20250309

namespace ModuleESolver
{

template <typename T, typename Device>
ESolver_KS_PW<T, Device>::ESolver_KS_PW()
{
    this->classname = "ESolver_KS_PW";
    this->basisname = "PW";
    // PW basis: the DFT+U object is the base class (no LCAO orbitals).
    this->dftu_.reset(new Plus_U_Base());
}

template <typename T, typename Device>
ESolver_KS_PW<T, Device>::~ESolver_KS_PW()
{
    //****************************************************
    // do not add any codes in this deconstructor funcion
    //****************************************************
    // delete Hamilt
    if (this->p_hamilt != nullptr)
    {
        delete this->p_hamilt;
        this->p_hamilt = nullptr;
    }

    // delete exx_helper
    if (this->exx_helper != nullptr)
    {
        delete this->exx_helper;
        this->exx_helper = nullptr;
    }

    // mohan add 2025-10-12
    this->stp.clean();
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::allocate_hamilt(const UnitCell &ucell)
{
    this->p_hamilt = new hamilt::HamiltPW<T, Device>(
        this->pelec->pot, this->pw_wfc, &this->kv, &this->ppcell, this->dftu_.get(), &ucell, &this->general_exx_info_);
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ESolver_KS::before_all_runners(ucell, inp);

    pw::validate_hybrid_nscf(inp, this->general_exx_info_);

    //! setup and allocation for pelec, potentials, etc.
    elecstate::setup_estate_pw(
        ucell, this->kv, this->sf, this->pelec, this->chr, this->locpp, this->ppcell, this->vsep_cell, this->pw_wfc,
        this->pw_rho, this->pw_rhod, this->pw_big, this->solvent, inp);

    if (inp.dft_plus_u)
    {
        const System_para &sys = PARAM.globalv;
        this->dftu_->init_base(
            ucell, sys.npol, inp.nspin, inp.l_channel, inp.yukawa_potential, inp.yukawa_lambda, sys.global_readin_dir,
            sys.global_out_dir, inp.init_chg, inp.device, sys.hubbard_u, sys.uramping, inp.init_occ_mat,
            inp.mixing_dftu, inp.mixing_beta, DFTU_BASE::SOC_LAYOUT_PAULI);
    }

    this->stp.before_runner(ucell, this->kv, this->sf, *this->pw_wfc, this->ppcell.lmaxkb, *this->inp_);

    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "INIT BASIS");

    //! Create exx_helper based on device and precision
    const bool is_gpu = (inp.device == "gpu");
    const bool is_single = (inp.precision == "single");

#if ((defined __CUDA) || (defined __ROCM))
    if (is_gpu)
    {
        if (is_single)
        {
            this->exx_helper = new Exx_Helper<std::complex<float>, base_device::DEVICE_GPU>();
        }
        else
        {
            this->exx_helper = new Exx_Helper<std::complex<double>, base_device::DEVICE_GPU>();
        }
    }
    else
#endif
    {
        if (is_single)
        {
            this->exx_helper = new Exx_Helper<std::complex<float>, base_device::DEVICE_CPU>();
        }
        else
        {
            this->exx_helper = new Exx_Helper<std::complex<double>, base_device::DEVICE_CPU>();
        }
    }

    //! Initialize exx pw
    this->exx_helper->init(ucell, inp, this->pelec->wg, this->general_exx_info_);
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::before_scf(UnitCell &ucell, const int istep)
{
    ModuleBase::TITLE("ESolver_KS_PW", "before_scf");
    ModuleBase::timer::start("ESolver_KS_PW", "before_scf");

    this->istep_ = istep;

    ESolver_KS::before_scf(ucell, istep);

    //! Init variables (once the cell has changed)
    pw::update_cell_pw(ucell, this->ppcell, this->kv, this->pw_wfc, *this->inp_);

    if (ucell.cell_parameter_updated)
    {
        this->stp.p_psi_init->prepare_init(this->inp_->pw_seed, istep);
    }

    //! Init Hamiltonian (cell changed)
    //! Operators in HamiltPW should be reallocated once cell changed
    //! delete Hamilt if not first scf
    if (this->p_hamilt != nullptr)
    {
        delete this->p_hamilt;
        this->p_hamilt = nullptr;
    }

    //! Allocate HamiltPW
    this->allocate_hamilt(ucell);

    //! Setup potentials (local, non-local, spin constraint, DFT-1/2)
    psi::Psi<std::complex<double>, Device> *onsite_psi = nullptr;
    const bool spinor_rt = this->inp_->esolver_type == "tddft" && this->inp_->nspin == 4;
    if (this->inp_->onsite_radius > 0 && !spinor_rt)
    {
        this->stp.update_psi_d();
        onsite_psi = this->stp.template get_psi_d<T, Device>();
    }
    pw::setup_pot(
        istep, ucell, this->kv, this->sf, this->pelec, this->Pgrid, this->chr, this->locpp, this->ppcell,
        this->vsep_cell, this->stp.template get_psi_t<T, Device>(), onsite_psi, this->p_hamilt, this->pw_wfc,
        this->pw_rhod, PARAM.globalv.global_out_dir, *this->inp_);

    // RT-TDDFT must bind the endpoint field before wavefunction initialization uses H.
    // This hook is a no-op for ordinary DFT.
    this->prepare_init_hamilt(ucell);
    // setup psi (electronic wave functions)
    this->stp.init(this->p_hamilt);

    //! Setup EXX helper for Hamiltonian and psi
    exx_helper->before_scf(
        this->p_hamilt, this->stp.template get_psi_t<T, Device>(), *this->inp_, this->general_exx_info_);

    if (this->inp_->calculation == "nscf" && this->general_exx_info_.cal_exx)
    {
        const Input_para &inp = *this->inp_;
        const std::string &readin_dir = PARAM.globalv.global_readin_dir;
        Exx_Helper<T, Device>* helper = static_cast<Exx_Helper<T, Device> *>(this->exx_helper);
        pw::prepare_exx_nscf<T, Device>(inp, ucell, this->pw_wfc, *helper->op_exx, readin_dir);
    }

    ModuleBase::timer::end("ESolver_KS_PW", "before_scf");
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::prepare_init_hamilt(const UnitCell &ucell)
{
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::iter_init(UnitCell &ucell, const int istep, const int iter)
{
    ESolver_KS::iter_init(ucell, istep, iter);

    // query DeltaSpin convergence for U-ramping; treat as converged when disabled
    bool mag_converged = true;
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<std::complex<double>> &sc =
            spinconstrain::SpinConstrain<std::complex<double>>::getScInstance();
        mag_converged = sc.mag_converged();
    }

    const int iter_limit = this->scf_iter_limit(istep);
    int occupation_size = 0;
    if (this->inp_->dft_plus_u && this->dftu_->has_occ_mixer())
    {
        occupation_size = this->dftu_->occ_mixer().flat_size();
    }
    const bool mixing_restarted = module_charge::chgmixing_ks_pw(
        iter, iter_limit, this->p_chgmix, occupation_size, *this->inp_);
    if (this->inp_->dft_plus_u)
    {
        const Plus_U_Base::URampingStatus ramp
            = this->dftu_->update_uramping_stage(mixing_restarted, mag_converged, std::cout);
        if (mixing_restarted && ramp.active && !ramp.at_target)
        {
            // Re-arm threshold scheduling for the next U stage, including a
            // restart at which DeltaSpin has temporarily blocked U advancement.
            this->p_chgmix->mixing_restart_step = iter_limit + 1;
        }
    }

    // mohan move harris functional here, 2012-06-05
    // use 'rho(in)' and 'v_h and v_xc'(in)
    this->pelec->f_en.deband_harris = this->pelec->cal_delta_eband(ucell);

    // update local occupations for DFT+U
    // should before lambda loop in DeltaSpin
    DFTU_BASE::iter_init_dftu_pw(
        iter, istep, *this->dftu_, this->stp.template get_psi_t<T, Device>(), this->pelec->wg, ucell, this->p_chgmix,
        this->inp_->dft_plus_u, this->kv.isk.data(), this->inp_->nspin, this->inp_->kpar);

    // mohan add 2025-11: push DFT+U energy from Plus_U instance to ElecState
    if (this->inp_->dft_plus_u)
    {
        this->pelec->set_dftu_energy(this->dftu_->get_energy());
    }
}

// Temporary, it should be replaced by hsolver later.
template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::hamilt2rho_single(
    UnitCell &ucell,
    const int istep,
    const int iter,
    const double ethr)
{
    ModuleBase::timer::start("ESolver_KS_PW", "hamilt2rho_single");

    // reset energy
    this->pelec->f_en.eband = 0.0;
    this->pelec->f_en.demet = 0.0;

    // setup diagonalization parameters
    hsolver::setup_diago_params_pw<T, Device>(istep, iter, ethr, *this->inp_);

    bool skip_charge = this->inp_->calculation == "nscf" ? true : false;

    // run the inner lambda loop to contrain atomic moments with the DeltaSpin method
    bool skip_solve = pw::run_deltaspin_lambda_loop(iter - 1, this->drho, *this->inp_, GlobalV::ofs_running);
    if (skip_solve)
    {
        // Fetch the most recent DeltaSpin RMS for display in the SCF iteration table.
        spinconstrain::SpinConstrain<std::complex<double>> &sc =
            spinconstrain::SpinConstrain<std::complex<double>>::getScInstance();
        this->ds_rms_ = sc.get_last_rms_error();
    }

    if (!skip_solve)
    {
        hsolver::HSolverPW<T, Device> hsolver_pw_obj(
            this->pw_wfc, this->inp_->calculation, this->inp_->basis_type, this->inp_->ks_solver,
            PARAM.globalv.use_uspp, this->inp_->nspin, hsolver::DiagoIterAssist<T, Device>::SCF_ITER,
            hsolver::DiagoIterAssist<T, Device>::PW_DIAG_NMAX, hsolver::DiagoIterAssist<T, Device>::PW_DIAG_THR,
            hsolver::DiagoIterAssist<T, Device>::need_subspace, this->inp_->nbands, this->inp_->diago_smooth_ethr,
            this->inp_->pw_diag_ndim, this->inp_->lobpcg_locking,
            this->inp_->diag_subspace, this->inp_->nb2d, this->inp_->use_k_continuity);

        // the iterative eigensolvers see the Hamiltonian only through this operator
        hamilt::HamiltHSOperator<T, Device> op(static_cast<hamilt::Hamilt<T, Device> *>(this->p_hamilt), this->pw_wfc);
        hsolver_pw_obj.solve(
            op, *this->stp.template get_psi_t<T, Device>(), this->pelec, this->pelec->ekb.c, GlobalV::RANK_IN_POOL,
            GlobalV::NPROC_IN_POOL, GlobalV::ofs_running, skip_charge);
    }

    // symmetrize the charge density
    module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rhod, ucell.symm);

    ModuleBase::timer::end("ESolver_KS_PW", "hamilt2rho_single");
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
    std::ofstream& running_log = GlobalV::ofs_running;
    const System_para& system = PARAM.globalv;
    // Related to EXX
    bool cal_exx = general_exx_info_.cal_exx;
    double hybrid_alpha = general_exx_info_.hybrid_alpha;
    if (cal_exx && this->inp_->calculation != "nscf" && !exx_helper->get_op_first_iter())
    {
        this->pelec->set_exx(
            exx_helper->cal_exx_energy(this->stp.template get_psi_t<T, Device>()), cal_exx, hybrid_alpha);
    }

    // deband is calculated from "output" charge density
    this->pelec->f_en.deband = this->pelec->cal_delta_eband(ucell);

    // Call iter_finish() of ESolver_KS
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<std::complex<double>>& sc
            = spinconstrain::SpinConstrain<std::complex<double>>::getScInstance();
        const double escon = sc.cal_escon();
        this->pelec->set_spin_constrain_energy(escon);
    }
    const bool observe_scf = ScfDiagnostics::scf_diagnostics_enabled() && this->inp_->dft_plus_u == 1;
    double charge_residual = 0.0;
    double magnetic_residual = 0.0;
    double charge_l2 = 0.0;
    double magnetic_l2 = 0.0;
    if (observe_scf)
    {
        if (this->inp_->nspin != 2 || this->inp_->precision != "double")
        {
            ModuleBase::WARNING_QUIT("SCF diagnostics", "PW observer requires nspin=2, precision=double");
        }
        module_charge::cal_spin_channel_residuals(
            this->chr, this->inp_->nelec, *this->chr.rhopw, ucell.omega, charge_residual, magnetic_residual);
        module_charge::cal_spin_channel_residuals_l2(
            this->chr, this->inp_->nelec, *this->chr.rhopw, ucell.omega, charge_l2, magnetic_l2);
    }
    ESolver_KS::iter_finish(ucell, istep, iter, conv_esolver);
    if (observe_scf)
    {
        ScfDiagnostics::ScfDiagnosticStep diagnostic_step;
        diagnostic_step.output_dir = system.global_out_dir;
        diagnostic_step.basis_type = "pw";
        diagnostic_step.scf_thr_type = this->inp_->scf_thr_type;
        diagnostic_step.has_l2_channels = true;
        diagnostic_step.charge_residual_l2 = charge_l2;
        diagnostic_step.magnetic_residual_l2 = magnetic_l2;
        diagnostic_step.rank = GlobalV::MY_RANK;
        diagnostic_step.ionic_step = istep + 1;
        diagnostic_step.iteration = iter;
        diagnostic_step.threshold = this->scf_thr;
        diagnostic_step.drho = this->drho;
        diagnostic_step.charge_residual = charge_residual;
        diagnostic_step.magnetic_residual = magnetic_residual;
        const ModuleBase::TimePoint observer_time = ModuleBase::get_time();
        diagnostic_step.wall_seconds = ModuleBase::get_duration(this->iter_time, observer_time);
        diagnostic_step.restart_count = this->p_chgmix->mixing_restart_count;
        diagnostic_step.restart_scheduled_step = this->p_chgmix->mixing_restart_step;
        diagnostic_step.restart_executed = this->inp_->mixing_restart > 0.0
            && iter == this->p_chgmix->mixing_restart_step && this->p_chgmix->mixing_restart_count > 0;
        diagnostic_step.converged = conv_esolver;
        diagnostic_step.gap_eV = this->pelec->bandgap * ModuleBase::Ry_to_eV;
        diagnostic_step.total_magnetism = ucell.magnet.tot_mag;
        diagnostic_step.absolute_magnetism = ucell.magnet.abs_mag;
        diagnostic_step.total_energy_eV = this->pelec->f_en.etot * ModuleBase::Ry_to_eV;
        diagnostic_step.source_band_correction_eV = this->dftu_->get_energy() * ModuleBase::Ry_to_eV;
        diagnostic_step.mixing_type = this->inp_->mixing_mode;
        diagnostic_step.beta = this->p_chgmix->get_mixing_beta();
        diagnostic_step.beta_mag = this->inp_->mixing_beta_mag;
        diagnostic_step.mixing_dftu = this->inp_->mixing_dftu;
        diagnostic_step.mixing_dmr = this->inp_->mixing_dmr;
        diagnostic_step.mixing_restart = this->inp_->mixing_restart;
        diagnostic_step.uramping_eV = this->dftu_->get_uramping() * ModuleBase::Ry_to_eV;
        diagnostic_step.u_converged = this->dftu_->u_converged();
        const bool input_ready = iter > 1 || istep > 0 || this->dftu_->is_occmat_ready();
        const std::vector<ScfDiagnostics::ScfOccupationBlock> blocks = DFTU_BASE::observe_occ_pw<Device>(
            this->stp.template get_psi_t<T, Device>(), this->pelec->wg, ucell, this->kv.isk.data(),
            this->inp_->kpar, *this->dftu_, input_ready);
        ScfDiagnostics::write_scf_diagnostics(diagnostic_step, blocks, running_log);
    }


    // D in USPP needs vloc, thus needs update when veff updated
    // calculate the effective coefficient matrix for non-local
    // pp projectors, liuyu 2023-10-24
    if (system.use_uspp)
    {
        ModuleBase::matrix veff = this->pelec->pot->get_eff_v();
        this->ppcell.cal_effective_D(veff, this->pw_rhod, ucell);
    }

    // Handle EXX-related operations after SCF iteration.
    // EXX may override conv_esolver (true -> false) to request an SCF rerun
    // after updating the exact-exchange operator. Capture the SCF-converged
    // state before the call so we can detect that case and signal
    // ESolver_KS::runner via scf_rerun_ to restart the SCF loop at iter=1.
    // This replaces the historical iter=0 restart-signal trick (EXX wrote 0
    // into the iter reference), which crashed DFT+U occupation-matrix writers
    // validating iter>=1 and broke the 1-based iteration invariant.
    const bool scf_converged = conv_esolver;
    exx_helper->iter_finish(
        this->pelec, &this->chr, this->stp.template get_psi_t<T, Device>(), ucell, *this->inp_, conv_esolver, iter);
    if (scf_converged && !conv_esolver)
    {
        this->scf_rerun_ = true;
    }

    // check if oscillate for delta_spin method
    pw::check_deltaspin_oscillation(iter, this->drho, this->p_chgmix, *this->inp_);

    // overwrite occ_mat.txt with the latest occupation matrix and the
    // actual charge-density residual of this electronic step. At the very
    // first step (istep 0, iter 1) the PW occupation matrix exists only if
    // it was loaded from file; otherwise it is first available at iter 2.
    const int iter_limit = this->scf_iter_limit(istep);
    const DFTU_BASE::OccmatOutputCfg occmat_cfg{this->inp_->out_freq_ion, this->inp_->out_freq_elec, iter_limit,
        this->inp_->out_occ_mat, this->inp_->dft_plus_u};
    const DFTU_BASE::OccmatStepInfo occmat_step{istep, iter, this->scf_thr, this->drho};
    // Read globalv values once into locals so the repeated DFT+U call sites
    // below do not each re-enter the global dependency surface.
    const std::string &global_out_dir = system.global_out_dir;
    const bool occmat_ready = (iter > 1 || istep > 0 || this->dftu_->is_occmat_ready());
    if (occmat_ready)
    {
        DFTU_BASE::write_latest_occmat(
            *this->dftu_, ucell, global_out_dir, occmat_step, occmat_cfg, DFTU_BASE::SOC_LAYOUT_PAULI);
    }

    // append the current electronic-step section to occ_matg{#}.txt
    // At istep 0 / iter 1 the PW occupation matrix does not exist yet,
    // unless it was loaded from dm_onsite_ini.txt or a previous
    // occ_mat.txt; snapshot an "N/A" placeholder in that case.
    DFTU_BASE::append_ion_step_snapshot(
        *this->dftu_, ucell, global_out_dir, occmat_step, conv_esolver, occmat_ready, occmat_cfg,
        DFTU_BASE::SOC_LAYOUT_PAULI);

    // the output quantities
    if (!this->defer_iter_output(istep))
    {
        ModuleIO::ctrl_iter_pw(
            istep, iter, conv_esolver, this->stp, this->kv, this->pw_wfc, *this->inp_, false, running_log);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::after_scf(UnitCell &ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_KS_PW", "after_scf");
    ModuleBase::timer::start("ESolver_KS_PW", "after_scf");

    // Calculate kinetic energy density tau for ELF if needed
    if (this->inp_->out_elf[0] > 0)
    {
        elecstate::ElecStatePW<T, Device>* elec_pw = static_cast<elecstate::ElecStatePW<T, Device> *>(this->pelec);
        psi::Psi<T, Device>& psi = *this->stp.template get_psi_t<T, Device>();
        elec_pw->cal_tau(psi);
    }

    ESolver_KS::after_scf(ucell, istep, conv_esolver);

    // Output quantities
    ModuleIO::ctrl_scf_pw<T, Device>(
        istep, ucell, this->pelec, this->chr, this->ppcell, this->kv, this->pw_wfc, this->pw_rho, this->pw_rhod,
        this->pw_big, this->stp, this->Pgrid, *this->inp_, GlobalV::ofs_running);

    ModuleBase::timer::end("ESolver_KS_PW", "after_scf");
}

template <typename T, typename Device>
double ESolver_KS_PW<T, Device>::cal_energy()
{
    return this->pelec->f_en.etot;
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::cal_force(BaseCell &basecell, ModuleBase::matrix &force)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    Forces<double, Device> ff(ucell.nat);

    // mohan add 2025-10-12
    this->stp.update_psi_d();

    // Calculate forces
    ff.cal_force(
        this->inp_->nspin, PARAM.globalv.domag, PARAM.globalv.domag_z, this->inp_->gga_grad,
        this->inp_->dft_plus_u || this->inp_->sc_mag_switch, ucell, force, this->get_vdw_result(), *this->pelec,
        this->pw_rhod, &ucell.symm, &this->sf, this->solvent, this->dftu_.get(), &this->locpp, &this->ppcell, &this->kv,
        this->pw_wfc, this->stp.template get_psi_d<T, Device>());
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::cal_stress(BaseCell &basecell, ModuleBase::matrix &stress)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    Stress_PW<double, Device> ss(this->pelec);

    // mohan add 2025-10-12
    this->stp.update_psi_d();

    ss.cal_stress(
        this->inp_->nspin, PARAM.globalv.domag, PARAM.globalv.domag_z, this->inp_->gga_grad,
        PARAM.globalv.gamma_only_pw, stress, ucell, this->get_vdw_result(), *this->dftu_, this->locpp, this->ppcell,
        this->pw_rhod, &ucell.symm, &this->sf, &this->kv, this->pw_wfc, this->general_exx_info_,
        this->stp.template get_psi_d<T, Device>());

    // external stress
    double unit_transform = 0.0;
    unit_transform = ModuleBase::RYDBERG_SI / pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    double external_stress[3] = {this->inp_->press1, this->inp_->press2, this->inp_->press3};
    for (int i = 0; i < 3; i++)
    {
        stress(i, i) -= external_stress[i] / unit_transform;
    }
}

template <typename T, typename Device>
void ESolver_KS_PW<T, Device>::after_all_runners(BaseCell &basecell)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ESolver_KS::after_all_runners(ucell);

    ModuleIO::ctrl_runner_pw<T, Device>(
        ucell, this->pelec, this->pw_wfc, this->pw_rho, this->pw_rhod, this->chr, this->kv, this->stp, this->sf,
        this->ppcell, this->solvent, this->Pgrid, this->istep_, *this->inp_, GlobalV::ofs_running);

    elecstate::teardown_estate_pw(this->pelec, this->vsep_cell);
}

template class ESolver_KS_PW<std::complex<float>, base_device::DEVICE_CPU>;
template class ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class ESolver_KS_PW<std::complex<float>, base_device::DEVICE_GPU>;
template class ESolver_KS_PW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace ModuleESolver
