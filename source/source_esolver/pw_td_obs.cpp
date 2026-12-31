#include "source_esolver/esolver_ks_pw_tddft.h"

#include "source_base/constants.h"
#include "source_base/global_variable.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/timer.h"
#include "source_cell/cell_tools.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_hamilt/module_vdw/vdw.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_ctrl/ctrl_output_pw.h"
#include "source_io/module_ctrl/ctrl_output_td_pw.h"
#include "source_io/module_current/td_current_pw.h"
#include "source_io/module_current/td_spin_pw_io.h"
#include "source_io/module_energy/td_eij_io.h"
#include "source_io/module_output/td_conserv_io.h"
#include "source_pw/module_pwdft/force_pw.h"

#include <complex>
#include <vector>

namespace ModuleESolver
{
template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::init_obs(const UnitCell &ucell, const Input_para &inp)
{
    // Prepare current and spin evaluators once on the common PW grids.
    current_req_.charge_total = inp.out_current == 1;
    current_req_.charge_ions = current_req_.charge_total && unitcell::if_atoms_can_move(ucell.atoms, ucell.ntype);
    current_req_.charge_per_k = current_req_.charge_total && inp.out_current_k;
    current_req_.spin_current = inp.nspin == 4 && inp.td_out_spincur;
    sampler_.reset(
        new pw::TDEndpointPW<T, Device>(*this->pw_wfc, this->ppcell, *field_, td_prop_->orbitals(), inp, current_req_));
    vel_.initialize(ucell, *this->pw_wfc, this->kv, this->ppcell);

    if (inp.nspin == 4)
    {
        spin_.initialize(
            ucell, *this->pw_rhod, *this->pw_wfc, this->kv, this->sf, this->ppcell, inp.td_out_mag, inp.orbital_dir,
            inp.onsite_radius, inp.td_out_torque);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_observables(
    const UnitCell &cell,
    int totstep,
    int rank,
    const std::string &directory)
{
    const Input_para &input = *this->inp_;
    const bool mag = input.nspin == 4 && input.td_out_mag != "none";
    const bool torque = input.nspin == 4 && input.td_out_torque;
    const psi::Psi<T, Device> &wave = *this->stp.template get_psi_t<T, Device>();
    const ModuleBase::Vector3<double> &a = field_->A_right_ha();

    // Each pair of observables shares its numerical work on all ranks.
    pw::TDCurrentResult currents;
    if (pw::need_current(current_req_))
    {
        currents = vel_.cal_current(wave, *this->pelec, a, current_req_, endpoint_.nl);
    }
    pw::TDSpinResultPW moments;
    if (mag || torque)
    {
        moments = spin_.cal_mag_torque(wave, *this->pelec, a, endpoint_.nl);
    }

    if (rank != 0)
    {
        return;
    }
    const double time_fs = totstep * field_->dt_ha() * ModuleBase::AU_to_FS;
    if (endpoint_.has_orb_deriv)
    {
        ModuleIO::write_orb_deriv(directory, totstep, time_fs, endpoint_.orb_deriv, &log_);
    }
    if (current_req_.charge_total)
    {
        const int nk = this->kv.get_nkstot() / (input.nspin == 2 ? 2 : 1);
        ModuleIO::write_current_pw(currents, totstep, nk, current_req_.charge_per_k, directory, &log_);
    }
    if (current_req_.charge_ions)
    {
        ModuleIO::write_ion_current_pw(currents, totstep, directory, &log_);
    }
    if (mag)
    {
        ModuleIO::write_td_mag(
            directory, totstep, time_fs, cell.orbital_fn, input.td_out_mag, input.orbital_dir, input.onsite_radius,
            moments, &log_);
    }
    if (torque)
    {
        ModuleIO::write_td_torque(directory, totstep, time_fs, moments, &log_);
    }
    if (current_req_.spin_current)
    {
        ModuleIO::write_spin_cur(directory, totstep, time_fs, currents.spin, &log_);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_conserv(const UnitCell &ucell, const int &totstep)
{
    if (this->inp_->td_out_stat)
    {
        const hsolver::TDOrbOps<T, Device> &orbitals = this->td_prop_->orbitals();
        const double local_npsi = orbitals.wave_electrons(this->pelec->wg);
        const hsolver::TDOrthStats &stats = totstep == 0 ? orbitals.orth_stats() : prop_stats_.orth;
        const bool full_gram = orbitals.orth_enabled();
        const pw::TDConserv values = pw::cal_td_conserv(
            local_npsi, this->chr, ucell.omega, this->pw_wfc->poolrank, stats.before, stats.after, full_gram);
        if (totstep == 0)
        {
            // Use the initial wavefunction and density electron counts as references for conservation diagnostics.
            npsi0_ = values.npsi;
            nrho0_ = values.nrho;
        }
        ModuleIO::print_conserv(values, npsi0_, nrho0_, totstep, full_gram, this->inp_->td_orthonormal, log_);
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::out_eij(int totstep)
{
    if (this->inp_->td_print_eij >= 0.0)
    {
        const psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
        const int nband = current.get_nbands();
        sampler_->for_each_eij(
            this->td_hamilt(), current, this->kv,
            [this, totstep, nband](int ik, int spin, const std::vector<std::complex<double>> &eij)
            {
                const ModuleIO::EijOutputInfo output{
                    this->inp_->td_print_eij, totstep + 1, this->niter, ik + 1, this->inp_->nspin, spin + 1};
                ModuleIO::print_eij(eij.data(), nband, nband, output, log_);
            });
    }
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::after_prop(UnitCell *cell, const int &totstep)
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
        totstep, this->niter, this->conv_esolver, this->stp, this->kv, this->pw_wfc, *this->inp_, true, log_);

    // Match the full-step log residual even when the last accepted retry has a smaller SCF residual.
    this->record_iteration(*cell, prop_stats_.residual, prop_stats_.duration);
    this->after_scf(*cell, totstep, this->conv_esolver);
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
void ESolver_KS_PW_TDDFT<T, Device>::cal_ion_force(UnitCell &cell, pw::IonForce *force)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "cal_ion_force");

    // Evaluate position and direct field forces at the same endpoint as the nuclear derivatives.
    Forces<double, Device> ff(cell.nat);

    this->stp.update_psi_d();
    const psi::Psi<std::complex<double>, Device> *wave = this->stp.template get_psi_d<T, Device>();
    const vdw::VdwResult *vdw_result = this->get_vdw_result();
    const Plus_U_Base *dftu = this->dftu_.get();
    const bool use_onsite = this->inp_->dft_plus_u || this->inp_->sc_mag_switch;

    ff.cal_force(
        endpoint_.nl, this->inp_->esolver_type, this->inp_->nspin, PARAM.globalv.domag, PARAM.globalv.domag_z,
        this->inp_->gga_grad, use_onsite, cell, &force->position, vdw_result, *this->pelec, this->pw_rhod, &cell.symm,
        &this->sf, this->solvent, dftu, &this->locpp, &this->ppcell, &this->kv, this->pw_wfc, wave);

    pw::finish_ion_force(cell, endpoint_.nuclear, force);

    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "cal_ion_force");
}

template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::after_prop(UnitCell *, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_observables(
    const UnitCell &,
    int,
    int,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::after_prop(UnitCell *, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_observables(
    const UnitCell &,
    int,
    int,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::out_eij(int);
#if defined(__CUDA) || defined(__ROCM)
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::after_prop(UnitCell *, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_observables(
    const UnitCell &,
    int,
    int,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::out_eij(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::init_obs(
    const UnitCell &, const Input_para &);
template double ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_energy();
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_force(
    BaseCell &, ModuleBase::matrix &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::cal_ion_force(
    UnitCell &, pw::IonForce *);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::after_prop(UnitCell *, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_observables(
    const UnitCell &,
    int,
    int,
    const std::string &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_conserv(
    const UnitCell &, const int &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::out_eij(int);
#endif
} // namespace ModuleESolver
