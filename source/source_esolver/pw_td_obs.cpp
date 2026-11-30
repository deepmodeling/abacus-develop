#include "source_esolver/esolver_ks_pw_tddft.h"

#include "source_base/global_variable.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/timer.h"
#include "source_cell/cell_tools.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_hamilt/module_vdw/vdw.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_ctrl/ctrl_output_pw.h"
#include "source_io/module_ctrl/ctrl_output_td_pw.h"
#include "source_io/module_energy/td_eij_pw.h"
#include "source_io/module_output/td_conserv_io.h"
#include "source_pw/module_pwdft/force_pw.h"
#include "source_pw/module_pwdft/hamilt_pw.h"
#include "source_pw/module_rt/td_pw.h"

#include <iostream>

namespace ModuleESolver
{
template <typename Device>
const hamilt::NLOrbData<double, Device> *force_orbs(const hamilt::NLOrbData<double, Device> *orbs)
{
    return orbs;
}

template <typename Device>
const hamilt::NLOrbData<double, Device> *force_orbs(const hamilt::NLOrbData<float, Device> *)
{
    // PW forces use double-precision orbitals and therefore require independent projections.
    return nullptr;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::init_obs(const UnitCell &ucell, const Input_para &inp)
{
    // Prepare current and spin evaluators once on the common PW grids.
    current_req_.charge_total = inp.out_current == 1;
    current_req_.charge_ions = current_req_.charge_total && unitcell::if_atoms_can_move(ucell.atoms, ucell.ntype);
    current_req_.charge_per_k = current_req_.charge_total && inp.out_current_k;
    current_req_.spin_current = inp.nspin == 4 && inp.td_out_spincur;
    vel_.initialize(ucell, *this->pw_wfc, this->kv, this->ppcell);

    if (inp.nspin == 4)
    {
        spin_.initialize(
            ucell, *this->pw_rhod, *this->pw_wfc, this->kv, this->sf, this->ppcell, inp.td_out_mag, inp.orbital_dir,
            inp.onsite_radius, inp.td_out_torque);
    }
}

template <typename T, typename Device>
const pw::PiDerivs &ESolver_KS_PW_TDDFT<T, Device>::prep_pi_derivs(const UnitCell &cell, const bool &need_inertia)
{
    const pw::PiDerivs *derivs = pi_sample_.pi_derivs(need_inertia);
    if (derivs != nullptr)
    {
        return *derivs;
    }
    const psi::Psi<T, Device> &wave = *this->stp.template get_psi_t<T, Device>();
    const std::vector<ModuleBase::Vector3<double>> vel = pw::td_ion_vel(cell, this->inp_->td_nl_motion);
    const ModuleBase::Vector3<double> &a = this->field_->A_right_ha();
    ModuleBase::Vector3<double> nl_a{0.0, 0.0, 0.0};
    ModuleBase::Vector3<double> adot{0.0, 0.0, 0.0};
    if (this->field_->gauge() == 1 && this->inp_->td_vg_nl != 0)
    {
        nl_a = a;
        adot = this->field_->efield_ha() * -1.0;
    }
    hamilt::HamiltPW<T, Device> *hamilt = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
    pw::TDHamiltPW<T, Device> op(hamilt, *this->pw_wfc, this->inp_->td_nl_motion);
    const Real *veff = this->pelec->pot->template get_veff_smooth_data<Real>();
    const std::vector<ModuleBase::Vector3<double>> tau = unitcell::cell_positions(cell);
    op.bind(veff, a, vel, tau);
    const bool need_grad = current_req_.charge_total || current_req_.charge_per_k || current_req_.spin_current;
    return pi_sample_.cal_pi(
        cell, *this->pw_wfc, this->kv, &this->ppcell, wave, this->pelec->wg, nl_a, adot, vel, need_inertia, need_grad,
        &op, &this->td_prop_->orbitals(), nullptr);
}

template <typename T, typename Device>
pw::TDEnergy ESolver_KS_PW_TDDFT<T, Device>::cal_end_energy(const UnitCell &cell, const ModuleBase::matrix &pi) const
{
    pw::TDEnergy energy;
    this->pelec->pot->td_field_energy(*this->pelec->charge, energy.elec_field, energy.ion_field);
    energy.smearing = this->pelec->f_en.demet;

    // Combine the accepted KS energy and field samples with the supplied nuclear velocity derivative.
    energy.potential = elecstate::cal_td_energy(
        this->pelec->f_en.etot, cell, pi, energy.elec_field, energy.ion_field, &energy.total, &energy.total_field,
        &energy.kinetic, &energy.vel_corr);
    return energy;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_energy(
    const pw::TDEnergy &energy,
    const int &istep,
    const int &rank,
    const std::string &output_dir) const
{
    const double dt = this->field_->dt_ha();
    ModuleIO::out_td_energy(
        output_dir, istep, dt, energy.total, energy.total_field, energy.elec_field, energy.ion_field, energy.kinetic,
        energy.vel_corr, energy.potential, energy.smearing, this->inp_->td_out_stat, rank, &log_, &std::cout);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_curr_spin(
    const UnitCell &ucell,
    const hamilt::NLOrbData<typename GetTypeReal<T>::type, Device> *nl_orbs,
    const int &istep,
    const int &rank,
    const std::string &output_dir)
{
    const psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
    const ModuleBase::Vector3<double> &vecpot = this->field_->A_right_ha();
    ModuleBase::Vector3<double> nonlocal_a{0.0, 0.0, 0.0};
    if (this->inp_->td_vg_nl != 0)
    {
        nonlocal_a = vecpot;
    }
    // Evaluate observables with the accepted endpoint geometry, field and nuclear velocities.
    const std::vector<ModuleBase::Vector3<double>> ion_vel = pw::td_ion_vel(ucell, this->inp_->td_nl_motion);
    const pw::TDCurrentResult currents =
        vel_.cal_current(current, *this->pelec, vecpot, nonlocal_a, ion_vel, current_req_, nl_orbs);

    pw::TDSpinResultPW moments;
    if (this->inp_->nspin == 4 && (this->inp_->td_out_mag != "none" || this->inp_->td_out_torque))
    {
        moments = spin_.cal_mag_torque(current, *this->pelec, vecpot, nonlocal_a, ion_vel, nl_orbs);
    }

    const double dt_ha = this->field_->dt_ha();
    const int nkstot = this->kv.get_nkstot();
    ModuleIO::out_curr_spin_pw(
        currents, moments, current_req_, this->inp_->td_out_mag, this->inp_->orbital_dir, this->inp_->onsite_radius,
        this->inp_->td_out_torque, ucell.orbital_fn, istep, dt_ha, this->inp_->nspin, nkstot, rank, output_dir, &log_);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_conserv(const UnitCell &ucell, const int &istep)
{
    if (this->inp_->td_out_stat)
    {
        const double local_npsi = this->td_prop_->orbitals().wave_electrons(this->pelec->wg);
        const hsolver::TDOrthStats &stats = this->td_prop_->orbitals().orth_stats();
        const bool full_gram = this->inp_->td_orthonormal != "none";
        const pw::TDConserv values = pw::cal_td_conserv(
            local_npsi, this->chr, ucell.omega, this->pw_wfc->poolrank, stats.before, stats.after, full_gram);
        if (istep == 0)
        {
            // Use the initial wavefunction and density electron counts as references for conservation diagnostics.
            npsi0_ = values.npsi;
            nrho0_ = values.nrho;
        }
        ModuleIO::print_conserv(values, npsi0_, nrho0_, istep, full_gram, this->inp_->td_orthonormal, log_);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_eij(int istep)
{
    if (this->inp_->td_print_eij >= 0.0)
    {
        psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
        hamilt::HamiltPW<T, Device> *hamilt = static_cast<hamilt::HamiltPW<T, Device> *>(this->p_hamilt);
        hamilt::HamiltHSOperator<T, Device> op(hamilt, this->pw_wfc);
        ModuleIO::print_eij_pw(
            op, this->td_prop_->orbitals(), current, this->kv, this->inp_->nspin, istep, this->niter,
            this->inp_->td_print_eij, log_);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::print_step(const int istep) const
{
    const int evolution_step = istep + 1;
    std::cout << " -------------------------------------------" << std::endl;
    std::cout << " STEP OF ELECTRON EVOLVE : " << evolution_step << std::endl;
    std::cout << " -------------------------------------------" << std::endl;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::after_prop(UnitCell *cell, const int &step)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "after_prop");

    // Commit the complete endpoint before writing restart data and observables.
    const psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
    history_.save(current, *this->pelec, this->chr, right_ions_);
    this->chr.save_rho_before_sum_band();

    const bool write_restart = this->inp_->out_chg[0] != -1 && this->inp_->calculation != "nscf";
    if (write_restart)
    {
        const System_para &system = PARAM.globalv;
        const bool write_tau = XC_Functional::get_ked_flag();
        const bool writer_pool = GlobalV::MY_POOL == 0;
        const bool log_write = GlobalV::MY_RANK == 0;
        const Parallel::ParaWorld pw_world = Parallel::make_pw_world();
        module_charge::write_density_restart(
            &this->chr, this->pw_rhod, cell->GT, system.global_out_dir, this->inp_->suffix, this->inp_->nspin,
            system.gamma_only_pw, write_tau, writer_pool, pw_world, log_write, &GlobalV::ofs_warning, &log_);
    }

    this->write_iter_bands();
    ModuleIO::ctrl_iter_pw(
        step, this->niter, this->conv_esolver, this->stp, this->kv, this->pw_wfc, *this->inp_, true, log_);

    // Match the full-step log residual even when the last accepted retry has a smaller SCF residual.
    this->record_iteration(*cell, prop_stats_.residual, prop_stats_.duration);
    this->after_scf(*cell, step, this->conv_esolver);
    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "after_prop");
}

template <typename T, typename Device>
double ESolver_KS_PW_TDDFT<T, Device>::cal_energy()
{
    return md_energy_;
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::cal_force(BaseCell &basecell, ModuleBase::matrix &force)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &cell = static_cast<UnitCell &>(basecell);

    // Reuse the integration force or evaluate a fixed-ion endpoint on demand.
    if (!endpoint_force_)
    {
        endpoint_force_.reset(new pw::IonForce);
        this->cal_ion_force(cell, endpoint_force_.get());
    }

    // The MD step-end hook reports the final endpoint force.
    const pw::IonForce &result = *endpoint_force_;
    force = result.total;
}

template <typename T, typename Device>
const hamilt::NLOrbData<double, Device> *ESolver_KS_PW_TDDFT<T, Device>::force_proj(
    ModuleBase::Vector3<double> *shift) const
{
    shift->set(0.0, 0.0, 0.0);
    if (this->field_->gauge() == 1)
    {
        const ModuleBase::Vector3<double> &a = this->field_->A_right_ha();
        if (this->inp_->td_vg_nl == 2)
        {
            *shift = a;
        }
        else if (this->inp_->td_vg_nl == 1 && a != *shift)
        {
            // The Hamiltonian uses shifted projectors while the force uses unshifted ones.
            return nullptr;
        }
    }
    if (!this->inp_->vnl_in_h || this->ppcell.nkb == 0)
    {
        return nullptr;
    }
    return force_orbs(&pi_sample_.orb_data());
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::cal_ion_force(UnitCell &cell, pw::IonForce *force)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "cal_ion_force");

    // 1) Borrow finalized nuclear derivatives or prepare the initial endpoint.
    const bool motion = this->inp_->td_nl_motion && this->inp_->vnl_in_h;
    const pw::PiDerivs &derivs = this->prep_pi_derivs(cell, motion);

    // 2) Evaluate position and direct field forces using matching endpoint overlaps.
    ModuleBase::Vector3<double> shift{0.0, 0.0, 0.0};
    const hamilt::NLOrbData<double, Device> *orbs = force_proj(&shift);
    const std::vector<ModuleBase::Vector3<double>> vel = pw::td_ion_vel(cell, this->inp_->td_nl_motion);
    const ModuleBase::Vector3<double> &electric = this->field_->efield_ha();
    Forces<double, Device> ff(cell.nat);

    this->stp.update_psi_d();
    const psi::Psi<std::complex<double>, Device> *wave = this->stp.template get_psi_d<T, Device>();
    const vdw::VdwResult *vdw_result = this->get_vdw_result();
    const Plus_U_Base *dftu = this->dftu_.get();
    const bool use_onsite = this->inp_->dft_plus_u || this->inp_->sc_mag_switch;

    ff.cal_force(
        orbs, this->inp_->esolver_type, shift, vel, electric, this->inp_->nspin, PARAM.globalv.domag,
        PARAM.globalv.domag_z, this->inp_->gga_grad, use_onsite, cell, &force->position, vdw_result, *this->pelec,
        this->pw_rhod, &cell.symm, &this->sf, this->solvent, dftu, &this->locpp, &this->ppcell, &this->kv, this->pw_wfc,
        wave);

    // 3) Complete the constrained acceleration and physical force from the same endpoint derivatives.
    pw::finish_ion_force(cell, derivs.hess, derivs.rate, motion, force);

    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "cal_ion_force");
}

template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template const hamilt::NLOrbData<double, base_device::DEVICE_CPU> *
ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::force_proj(ModuleBase::Vector3<double> *) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template const hamilt::NLOrbData<double, base_device::DEVICE_CPU> *
ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::force_proj(ModuleBase::Vector3<double> *) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::after_prop(UnitCell *, const int &);
template const pw::PiDerivs &ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::prep_pi_derivs(
    const UnitCell &, const bool &);
template pw::TDEnergy ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_end_energy(
    const UnitCell &, const ModuleBase::matrix &) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_energy(
    const pw::TDEnergy &,
    const int &,
    const int &,
    const std::string &) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_curr_spin(
    const UnitCell &,
    const hamilt::NLOrbData<float, base_device::DEVICE_CPU> *,
    const int &,
    const int &,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::print_step(int) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::after_prop(UnitCell *, const int &);
template const pw::PiDerivs &ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::prep_pi_derivs(
    const UnitCell &, const bool &);
template pw::TDEnergy ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_end_energy(
    const UnitCell &, const ModuleBase::matrix &) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_energy(
    const pw::TDEnergy &,
    const int &,
    const int &,
    const std::string &) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_curr_spin(
    const UnitCell &,
    const hamilt::NLOrbData<double, base_device::DEVICE_CPU> *,
    const int &,
    const int &,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::print_step(int) const;
#if defined(__CUDA) || defined(__ROCM)
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template const hamilt::NLOrbData<double, base_device::DEVICE_GPU> *
ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::force_proj(ModuleBase::Vector3<double> *) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template const hamilt::NLOrbData<double, base_device::DEVICE_GPU> *
ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::force_proj(ModuleBase::Vector3<double> *) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::after_prop(UnitCell *, const int &);
template const pw::PiDerivs &ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::prep_pi_derivs(
    const UnitCell &, const bool &);
template pw::TDEnergy ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_end_energy(
    const UnitCell &, const ModuleBase::matrix &) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_energy(
    const pw::TDEnergy &,
    const int &,
    const int &,
    const std::string &) const;
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_curr_spin(
    const UnitCell &,
    const hamilt::NLOrbData<float, base_device::DEVICE_GPU> *,
    const int &,
    const int &,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::print_step(int) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::after_prop(UnitCell *, const int &);
template const pw::PiDerivs &ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::prep_pi_derivs(
    const UnitCell &, const bool &);
template pw::TDEnergy ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_end_energy(
    const UnitCell &, const ModuleBase::matrix &) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_energy(
    const pw::TDEnergy &,
    const int &,
    const int &,
    const std::string &) const;
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_curr_spin(
    const UnitCell &,
    const hamilt::NLOrbData<double, base_device::DEVICE_GPU> *,
    const int &,
    const int &,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::print_step(int) const;
#endif
} // namespace ModuleESolver
