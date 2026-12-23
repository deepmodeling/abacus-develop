#include "source_esolver/esolver_ks_pw_tddft.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_cell/cell_tools.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_ctrl/ctrl_output_td_pw.h"
#include "source_io/module_efield/td_vecpot_io.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_output/print_info.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/elecstate_pw.h"
#include "source_pw/module_pwdft/hamilt_pw.h"
#include "source_pw/module_rt/td_conserv_pw.h"
#include "source_pw/module_rt/td_endpoint_pw.h"
#include "source_pw/module_rt/td_pw.h"

#include <algorithm>
#include <iostream>
#include <limits>

namespace ModuleESolver
{

template <typename T, typename Device>
ESolver_KS_PW_TDDFT<T, Device>::ESolver_KS_PW_TDDFT() : log_(GlobalV::ofs_running)
{
    this->classname = "ESolver_KS_PW_TDDFT";
    this->basisname = "PW";
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    // 1) Prepare the external field and optional vector-potential samples for electronic time stepping.
    this->field_ = elecstate::create_td_field_manager(inp);
    if (inp.td_max_halvings > 0)
    {
        const int parts = 1 << inp.td_max_halvings;
        for (const elecstate::TDField &field : this->field_->fields())
        {
            if (field.subdivisions() > std::numeric_limits<int>::max() / parts)
            {
                ModuleBase::WARNING_QUIT(
                    "ESolver_KS_PW_TDDFT", "td_max_halvings exceeds the field sampling integer range.");
            }
        }
    }
    if (inp.init_vecpot)
    {
        // An empty directory selects the calculation working directory.
        const std::vector<ModuleBase::Vector3<double>> samples = ModuleIO::read_td_vecpot("");
        this->field_->set_A_samples(samples);
    }

    // 2) Initialize the common PW data (before checking the resolved XC functional and RT capabilities).
    ESolver_KS_PW<T, Device>::before_all_runners(ucell, inp);

    // The parent resolves the XC functional, including pseudopotential defaults.
    const int xc_type = XC_Functional::get_func_type();
    pw::check_td_input(inp, xc_type, this->general_exx_info_.cal_exx);

    // 3) Prepare ionic operators, orbital processing and accepted-state storage on the initialized PW grids.
    this->init_td(&ucell, inp);

    // 4) Initialize the requested endpoint observables.
    this->init_obs(ucell, inp);

    const int rank = GlobalV::MY_RANK;
    const std::string &out_dir = PARAM.globalv.global_out_dir;

    // 5) Prepare the enabled field output files before sampling begins.
    ModuleIO::prep_td_out(*this->field_, out_dir, inp.out_vecpot, inp.out_efield, inp.init_vecpot, rank, &log_);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::runner(BaseCell &basecell, const int istep)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &cell = static_cast<UnitCell &>(basecell);

    const int steps_per_md = this->inp_->estep_per_md;
    const bool moving = unitcell::if_atoms_can_move(cell.atoms, cell.ntype);

    // 1) Establish the initial electronic state once through the common SCF driver and its after_scf hook.
    if (istep == 0)
    {
        if (moving)
        {
            pw::check_td_ions(*this->inp_);
        }
        ESolver_KS::runner(cell, 0);

        if (moving || this->inp_->mdp.md_nstep != 1)
        {
            return;
        }
    }

    // 2) Each moving-ion MD step spans one electronic interval; fixed ions may schedule several.
    const int md_interval = std::max(istep, 1);
    const int first_totstep = (md_interval - 1) * steps_per_md + 1;
    for (int estep = 0; estep < steps_per_md; ++estep)
    {
        const int totstep = first_totstep + estep;
        const bool need_force = estep + 1 == steps_per_md;
        this->prop_step(&cell, totstep, need_force);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::prop_step(UnitCell *cell, const int &totstep, const bool &need_force)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "prop_step");
    const ModuleBase::TimePoint started = ModuleBase::get_time();
    prop_stats_ = IntervalStats();

    // 1) Prepare this electronic interval and the ionic path shared by all retries.
    const double dt = field_->dt_ha();
    const double left_time = (totstep - 1) * dt;
    const double right_time = totstep * dt;
    const pw::TDIonPath path(history_.ions(), *cell, left_time, right_time);
    endpoint_force_.reset();
    this->before_scf(*cell, totstep);
    ModuleBase::GlobalFunc::DONE(log_, "INIT SCF");
    const elecstate::TDFieldState full = field_->field_state();

    // 2) Propagate the electrons, recursively halving unconverged intervals as needed.
    const bool need_derivs = need_force && this->inp_->td_nl_motion && this->inp_->vnl_in_h;
    const bool converged = advance_interval(cell, totstep, 0, 0, full, path, need_derivs, nullptr, &prop_stats_);

    // 3) Restore the full-step field and report statistics from accepted subintervals.
    field_->bind_field(full);
    this->conv_esolver = converged;
    hsolver::TDOrthStats orth;
    orth.before = prop_stats_.before;
    orth.after = prop_stats_.after;
    this->td_prop_->orbitals().set_orth_stats(orth);
    ModuleIO::print_td_step(totstep, prop_stats_.iters, prop_stats_.residual, converged, &log_);

    // 4) For moving ions, evaluate the force and MD energy at the predicted endpoint velocity.
    if (!path.is_fixed())
    {
        endpoint_force_.reset(new pw::IonForce);
        this->cal_ion_force(*cell, endpoint_force_.get());
        const pw::PiDerivs &derivs = this->prep_pi_derivs(*cell, false);
        const pw::TDEnergy energy = pw::cal_end_energy(*this->pelec, *cell, derivs.pi);
        md_energy_ = energy.potential;
    }

    // 5) Record elapsed time and save fixed-ion results.
    // Moving-ion results are saved by finish_ions after MD updates the velocity.
    const ModuleBase::TimePoint finished = ModuleBase::get_time();
    prop_stats_.duration = ModuleBase::get_duration(started, finished);
    if (path.is_fixed())
    {
        this->after_prop(cell, totstep);
    }

    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "prop_step");
}

template <typename T, typename Device>
bool ESolver_KS_PW_TDDFT<T, Device>::advance_interval(
    UnitCell *cell,
    const int &totstep,
    const int &retry_index,
    const int &retry_depth,
    const elecstate::TDFieldState &full,
    const pw::TDIonPath &ions,
    const bool &need_derivs,
    const double *right_ewald,
    IntervalStats *stats)
{
    // 1) Start each retry subinterval from the latest accepted electronic state and bind its external field.
    hamilt::HamiltPW<T, Device> *sample_hamilt = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
    pw::TDHamiltPW<T, Device> op(sample_hamilt, *this->pw_wfc, this->inp_->td_nl_motion);
    pi_sample_.clear_sample(&op);
    const int retry_parts = 1 << retry_depth;
    psi::Psi<T, Device> &wave = *this->stp.template get_psi_t<T, Device>();
    this->history_.restore(&wave, this->pelec, &this->chr);
    this->td_prop_->orbitals().reset_orth_stats();
    const elecstate::TDFieldState trial = this->field_->subinterval(full, retry_index, retry_parts);
    this->field_->bind_field(trial);

    // 2) Locate the method's ionic sample and the right endpoint using times derived from the original step.
    // CN samples the midpoint. ETRS and PT-CN use the left endpoint for the predictor.
    const double left_ha = (totstep - 1 + static_cast<double>(retry_index) / retry_parts) * full.dt;
    const double right_ha = (totstep - 1 + static_cast<double>(retry_index + 1) / retry_parts) * full.dt;
    const double sample_time = this->td_prop_->sample_time(left_ha, right_ha);
    prop_ions_ = ions.at(sample_time);
    right_ions_ = ions.at(right_ha);

    // 3) Prepare the right-endpoint potential, core density and ion-ion energy for the electronic iterations.
    ion_ops_->update_pot(right_ions_, this->pelec->pot);
    if (!ions.is_fixed() && !this->inp_->test_skip_ewald)
    {
        // History restoration replaces energies, so always install the current endpoint's Ewald value.
        if (right_ewald != nullptr)
        {
            this->pelec->f_en.ewald_energy = *right_ewald;
        }
        else
        {
            this->pelec->f_en.ewald_energy = ion_ops_->cal_ewald(this->inp_->test_energy, &log_);
        }
    }
    const double ewald = this->pelec->f_en.ewald_energy;
    this->prepare_init_hamilt(*cell);

    const double left_fs = left_ha * ModuleBase::AU_to_FS;
    const double right_fs = right_ha * ModuleBase::AU_to_FS;
    ModuleIO::print_td_trial(left_fs, right_fs, retry_depth, &log_, &std::cout);

    // 4) Iterate the endpoint density through the common SCF loop.
    // The predictor starts from the accepted left state. Each corrector uses the potential from iter_finish.
    const int iter_limit = this->scf_iter_limit(totstep);
    const bool conv = this->scf_loop(*cell, totstep, iter_limit);

    // 5) Accept a converged trial or one at the subdivision limit; otherwise solve the two halves in order.
    const bool accept_trial = conv || retry_depth == this->inp_->td_max_halvings;
    ModuleIO::print_td_result(this->niter, this->drho, conv, accept_trial, &log_);
    if (!accept_trial)
    {
        ModuleIO::print_td_retry(left_fs, right_fs, &std::cout);

        const int next_depth = retry_depth + 1;
        const int left_index = 2 * retry_index;
        const int right_index = left_index + 1;

        // Accept the left half first so the right half starts from its updated electronic and ionic history.
        const bool left_conv =
            advance_interval(cell, totstep, left_index, next_depth, full, ions, need_derivs, nullptr, stats);
        const bool right_conv =
            advance_interval(cell, totstep, right_index, next_depth, full, ions, need_derivs, &ewald, stats);
        return left_conv && right_conv;
    }

    // 6) Finalize each retained endpoint with its orbital density before saving it.
    const bool final_sample = retry_index + 1 == retry_parts;
    elecstate::ElecStatePW<T, Device> *estate = static_cast<elecstate::ElecStatePW<T, Device> *>(this->pelec);
    const bool rho_ready =
        this->td_prop_->accept_endpoint(&wave, totstep, this->niter, this->inp_->out_level == "ie", conv);
    pw::prep_td_rho(wave, estate, &this->chr, cell, *this->pw_rhod, rho_ready, this->inp_->nspin, this->inp_->imp_sol);
    if (final_sample)
    {
        const bool need_products = this->inp_->vnl_in_h;
        this->update_end_ks(cell, need_products, need_derivs);
    }

    // 7) Accumulate accepted subinterval statistics; rejected parent trials do not enter the step residual.
    const hsolver::TDOrthStats &trial_stats = this->td_prop_->orbitals().orth_stats();
    stats->before = std::max(stats->before, trial_stats.before);
    stats->after = std::max(stats->after, trial_stats.after);
    stats->residual = std::max(stats->residual, this->drho);
    stats->iters += this->niter;

    if (!final_sample)
    {
        // The next right subinterval starts here; after_prop saves the final endpoint,
        // after MD completes its velocity for moving ions.
        const psi::Psi<T, Device> *current = this->stp.template get_psi_t<T, Device>();
        this->history_.save(*current, *this->pelec, this->chr, right_ions_);
    }

    return conv;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::before_scf(UnitCell &ucell, const int totstep)
{
    // 1) Select the field for this electronic step and reset its orthogonality diagnostics.
    ModuleIO::print_td_header(totstep, &std::cout);
    this->prep_td_step(totstep);
    this->td_prop_->orbitals().reset_orth_stats();

    // 2) Initialize the common PW state and bind the initial ions at step zero.
    // During propagation, advance_interval applies the ionic samples required by each trial.
    if (totstep == 0)
    {
        // Clear endpoint forces before initializing a new trajectory.
        endpoint_force_.reset();
        if (this->p_hamilt != nullptr)
        {
            hamilt::HamiltPW<T, Device> *old_hamilt = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
            pw::TDHamiltPW<T, Device> op(old_hamilt, *this->pw_wfc, this->inp_->td_nl_motion);
            pi_sample_.clear_sample(&op);
        }
        else
        {
            pi_sample_.clear_sample(nullptr);
        }
        ESolver_KS_PW<T, Device>::before_scf(ucell, totstep);
        const unitcell::IonicState initial = unitcell::capture_ions(ucell, 0.0);
        ion_ops_->bind(initial);
    }

    // 3) Ensure the accepted-potential buffer matches the initialized grid before saving any endpoint.
    this->history_.prepare(*this->pelec->pot);
}

template <typename T, typename Device>
bool ESolver_KS_PW_TDDFT<T, Device>::defer_iter_output(const int totstep) const
{
    return totstep > 0;
}

template <typename T, typename Device>
int ESolver_KS_PW_TDDFT<T, Device>::scf_iter_limit(const int totstep) const
{
    return totstep > 0 ? this->inp_->td_scf_nmax : this->inp_->scf_nmax;
}

template <typename T, typename Device>
std::string ESolver_KS_PW_TDDFT<T, Device>::diag_policy(const int totstep) const
{
    if (totstep == 0)
    {
        return "ksdft";
    }
    return ESolver_KS::diag_policy(totstep);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::iter_init(UnitCell &ucell, const int totstep, const int iter)
{
    int ionic_step = 0;
    if (totstep > 0 && (this->inp_->mdp.md_nstep > 1 || unitcell::if_atoms_can_move(ucell.atoms, ucell.ntype)))
    {
        ionic_step = (totstep - 1) / this->inp_->estep_per_md + 1;
    }
    ModuleIO::write_head_td(log_, ionic_step, totstep, iter, this->basisname);
    ESolver_KS_PW<T, Device>::iter_init(ucell, totstep, iter);
}

template <typename T, typename Device>
ESolver_KS::DensityStage ESolver_KS_PW_TDDFT<T, Device>::density_stage(const int totstep, const int iter) const
{
    // The first RT iteration supplies an unmixed density prediction to iter_finish for rebuilding the endpoint
    // potential. Subsequent iterations use the common mixing and convergence checks to correct that prediction.
    if (totstep > 0 && iter == 1)
    {
        return ESolver_KS::DensityStage::predictor;
    }
    return ESolver_KS::DensityStage::standard;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::hamilt2rho_single(
    UnitCell &ucell,
    const int totstep,
    const int iter,
    const double ethr)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "hamilt2rho_single");

    // 1) At step zero, diagonalize the KS Hamiltonian and apply the requested initial orbital orthogonality treatment.
    if (totstep == 0)
    {
        ESolver_KS_PW<T, Device>::hamilt2rho_single(ucell, totstep, iter, ethr);

        psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
        elecstate::ElecStatePW<T, Device> &estate = *static_cast<elecstate::ElecStatePW<T, Device> *>(this->pelec);
        hamilt::Hamilt<T, Device> *hamilt = static_cast<hamilt::Hamilt<T, Device> *>(this->p_hamilt);
        hamilt::HamiltHSOperator<T, Device> op(hamilt, this->pw_wfc);
        pw::orth_init_pw(
            this->td_prop_->orbitals(), op, current, estate, this->chr, ucell, *this->pw_rhod, this->inp_->nspin,
            this->inp_->nbands, iter);

        ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "hamilt2rho_single");
        return;
    }

    // 2) Predict or correct the endpoint orbitals and select the right-endpoint operators for the band energy.
    ModuleBase::TITLE("ESolver_KS_PW_TDDFT", "hamilt2rho_single (RT-TDDFT)");
    psi::Psi<T, Device> *current = this->stp.template get_psi_t<T, Device>();
    elecstate::Potential &potential = *this->pelec->pot;
    hamilt::HamiltPW<T, Device> *hamilt_pw = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
    pw::TDHamiltPW<T, Device> op(hamilt_pw, *this->pw_wfc, this->inp_->td_nl_motion);

    const Real *veff = potential.template get_veff_smooth_data<Real>();
    const ModuleBase::matrix &shape = potential.get_veff_smooth();
    const int nveff = shape.nr * shape.nc;
    const bool detailed = this->inp_->out_level == "ie";
    this->td_prop_->evolve(
        &op, veff, nveff, this->history_, *this->field_, prop_ions_, right_ions_, current, totstep, iter, detailed);

    // 3) Construct the trial endpoint density from the propagated orbitals with the initial occupations held fixed.
    elecstate::ElecStatePW<T, Device> *estate = static_cast<elecstate::ElecStatePW<T, Device> *>(this->pelec);
    estate->psiToRho(*current);
    module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rhod, ucell.symm);

    // 4) Evaluate the band sum with the same endpoint potential used for the KS double-counting terms.
    // The common iter_finish then updates the potential from this density for the next corrector iteration.
    this->td_prop_->orbitals().cal_band_energy(op, *current, &this->pelec->ekb);
    elecstate::calEBand(this->pelec->ekb, this->pelec->wg, this->pelec->f_en);

    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "hamilt2rho_single");
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::after_scf(UnitCell &ucell, const int totstep, const bool conv_esolver)
{
    const int rank = GlobalV::MY_RANK;
    const std::string &out_dir = PARAM.globalv.global_out_dir;

    // 1) Write the accepted propagation field; prep_td_step already writes the initial field.
    if (totstep > 0)
    {
        ModuleIO::out_td_field(*this->field_, out_dir, totstep, this->inp_->out_vecpot, this->inp_->out_efield, rank);
    }

    // 2) Finalize the initial state's orthogonality check and rebuild its endpoint quantities if SCF is unconverged.
    if (totstep == 0 && !this->td_prop_->orbitals().orth_enabled())
    {
        const psi::Psi<T, Device> *current = this->stp.template get_psi_t<T, Device>();
        this->td_prop_->orbitals().check_initial(*current, this->niter);
    }
    if (!conv_esolver && totstep == 0)
    {
        const psi::Psi<T, Device> &wave = *this->stp.template get_psi_t<T, Device>();
        elecstate::ElecStatePW<T, Device> *estate = static_cast<elecstate::ElecStatePW<T, Device> *>(this->pelec);
        const bool rho_ready = false;
        pw::prep_td_rho(
            wave, estate, &this->chr, &ucell, *this->pw_rhod, rho_ready, this->inp_->nspin, this->inp_->imp_sol);
        this->update_end_ks(&ucell, false, false);
    }

    // 3) Bind endpoint potential, field and nuclear velocities for optional Eij output and common PW post-SCF
    // processing.
    hamilt::HamiltPW<T, Device> *hamilt = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
    pw::TDHamiltPW<T, Device> op(hamilt, *this->pw_wfc, this->inp_->td_nl_motion);
    const Real *veff = this->pelec->pot->template get_veff_smooth_data<Real>();
    const ModuleBase::Vector3<double> &vecpot = this->field_->A_right_ha();
    const std::vector<ModuleBase::Vector3<double>> vel = pw::td_ion_vel(ucell, this->inp_->td_nl_motion);
    const std::vector<ModuleBase::Vector3<double>> tau = unitcell::cell_positions(ucell);
    op.bind(veff, vecpot, vel, tau);
    this->out_eij(totstep);

    ESolver_KS_PW<T, Device>::after_scf(ucell, totstep, conv_esolver);

    // 4) Evaluate initial ionic dynamics once, including Pi for the endpoint energy.
    if (totstep == 0 && unitcell::if_atoms_can_move(ucell.atoms, ucell.ntype))
    {
        endpoint_force_.reset(new pw::IonForce);
        this->cal_ion_force(ucell, endpoint_force_.get());
    }

    // 5) Prepare shared endpoint overlaps and update the MD energy before reporting observables.
    const pw::PiDerivs &derivs = this->prep_pi_derivs(ucell, false);
    const hamilt::NLOrbData<Real, Device> *nl_orbs = nullptr;
    if (this->inp_->vnl_in_h && this->ppcell.nkb > 0)
    {
        nl_orbs = &pi_sample_.orb_data();
    }
    const pw::TDEnergy energy = pw::cal_end_energy(*this->pelec, ucell, derivs.pi);
    md_energy_ = energy.potential;
    const double dt = this->field_->dt_ha();
    ModuleIO::out_td_energy(
        out_dir, totstep, dt, energy.total, energy.total_field, energy.elec_field, energy.ion_field, energy.kinetic,
        energy.vel_corr, energy.potential, energy.smearing, this->inp_->td_out_stat, rank, &log_, &std::cout);

    // 6) Construct the propagator with the final occupations and seed the initial history.
    if (totstep == 0)
    {
        psi::Psi<T, Device> *current = this->stp.template get_psi_t<T, Device>();
        const unitcell::IonicState &initial_ions = ion_ops_->state();
        this->td_prop_->make_td_prop(*this->pw_wfc, *this->inp_, this->pelec->wg, this->kv.ik2iktot, log_);
        this->history_.save(*current, *this->pelec, this->chr, initial_ions);
    }

    // 7) Pass the prepared overlaps explicitly to current and spin sampling, then report conservation.
    this->out_curr_spin(ucell, nl_orbs, totstep, rank, out_dir);
    this->out_conserv(ucell, totstep);
}

template class ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>;
template class ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>;
template class ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace ModuleESolver
