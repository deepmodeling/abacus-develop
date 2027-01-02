#include "source_esolver/esolver_ks_pw_tddft.h"

#include "source_base/global_variable.h"
#include "source_base/timer.h"
#include "source_cell/cell_tools.h"
#include "source_io/module_ctrl/ctrl_output_td_pw.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_rt/td_endpoint_pw.h"

#include <type_traits>

namespace ModuleESolver
{
template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::init_td(UnitCell *cell, const Input_para &inp)
{
    // Bind ionic operators to the initialized PW grids and charge storage.
    const bool has_float = std::is_same<Real, float>::value;
    ion_ops_.reset(
        new pw::TDIonPW(cell, &this->sf, this->Pgrid, *this->pw_rhod, &this->chr, this->locpp.numeric, has_float));

    // Attach the field to the potential and initialize orbital processing.
    this->pelec->pot->set_td_field_manager(this->field_);
#ifdef __MPI
    const hsolver::diag_comm_info comm(this->pw_wfc->pool_world, this->pw_wfc->poolrank, this->pw_wfc->poolnproc);
#else
    const hsolver::diag_comm_info comm(0, 1);
#endif
    const int npol = cell->get_npol();
    this->td_prop_.reset(new pw::TDPropPW<T, Device>(*this->pw_wfc, inp, npol, this->kv.ik2iktot, comm, log_));
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::prepare_init_hamilt(const UnitCell &ucell)
{
    const Real *veff = this->pelec->pot->template get_veff_smooth_data<Real>();
    this->td_hamilt().prepare_interval(
        ucell, &this->ppcell, td_prop_->qmax(), veff, *field_, history_.ions(), prop_ions_);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::prep_td_step(const int totstep)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "prep_td_step");

    // 1) Reuse an already prepared step so repeated setup preserves its field sampling state.
    if (this->field_->current_step() == totstep)
    {
        ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "prep_td_step");
        return;
    }

    // 2) Sample scalar fields at the endpoint; advance an interval for vector-potential propagation.
    if (!this->field_->uses_vector_potential() || totstep == 0)
    {
        this->field_->prepare_sample(totstep);
    }
    else
    {
        const int interval_left = totstep - 1;
        this->field_->prepare_interval(interval_left, totstep);
    }

    // 3) Report the prepared field; after_scf writes propagation field files after interval acceptance.
    if (this->field_->gauge() == 1)
    {
        const ModuleBase::Vector3<double> &vecpot = this->field_->A_right_ha();
        ModuleIO::print_td_vecpot(vecpot, &log_);
    }

    if (totstep == 0)
    {
        const int rank = GlobalV::MY_RANK;
        const std::string &out_dir = PARAM.globalv.global_out_dir;
        ModuleIO::out_td_field(*this->field_, out_dir, totstep, this->inp_->out_vecpot, this->inp_->out_efield, rank);
    }

    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "prep_td_step");
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::sample_endpoint(UnitCell &cell, bool rebuild_energy, bool need_force)
{
    const psi::Psi<T, Device> &current = *this->stp.template get_psi_t<T, Device>();
    endpoint_ = sampler_->sample(cell, this->td_hamilt(), current, this->pelec, rebuild_energy, need_force);
}

template <typename T, typename Device>
void ESolver_KS_PW_TDDFT<T, Device>::finish_ions(
    UnitCell *ucell,
    const int istep,
    ModuleBase::matrix *force,
    double *energy)
{
    ModuleBase::timer::start("ESolver_KS_PW_TDDFT", "finish_ions");
    UnitCell &cell = *ucell;
    const bool moving = unitcell::if_atoms_can_move(cell.atoms, cell.ntype);
    if (istep > 0 && moving)
    {
        // Retain the continuous positions already used for electronic propagation.
        for (unitcell::IonicAtom &atom : right_ions_.atoms)
        {
            atom.velocity = cell.atoms[atom.type].vel[atom.index];
        }
        ion_ops_->bind(right_ions_);

        if (this->inp_->td_nl_motion)
        {
            // Reevaluate velocity-dependent quantities on the completed Verlet endpoint.
            this->prepare_init_hamilt(cell);
            this->sample_endpoint(cell, true, true);

            const psi::Psi<std::complex<double>, Device> &wave = *this->stp.template get_psi_d<T, Device>();
            pw::correct_ion_force(
                cell, endpoint_.nuclear, endpoint_.nl, *this->pelec, *this->pw_wfc, this->ppcell, wave,
                endpoint_force_.get());
        }

        // Save the completed ionic velocity with the electronic state before starting the next propagation step.
        const int totstep = istep * this->inp_->estep_per_md;
        this->after_prop(&cell, totstep);
    }

    // cal_force has prepared the integration force at initialization and at fixed-ion MD nodes.
    const pw::IonForce &result = *endpoint_force_;
    *force = result.total;
    *energy = md_energy_;
    ModuleIO::out_ion_force(&log_, cell, result, this->inp_->test_force, this->inp_->td_out_stat);
    ModuleBase::timer::end("ESolver_KS_PW_TDDFT", "finish_ions");
}

template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::init_td(
    UnitCell *, const Input_para &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::prepare_init_hamilt(const UnitCell &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::prep_td_step(int);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::sample_endpoint(
    UnitCell &, bool, bool);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_CPU>::finish_ions(
    UnitCell *,
    int,
    ModuleBase::matrix *,
    double *);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::init_td(
    UnitCell *, const Input_para &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::prepare_init_hamilt(const UnitCell &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::prep_td_step(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::sample_endpoint(
    UnitCell &, bool, bool);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_CPU>::finish_ions(
    UnitCell *,
    int,
    ModuleBase::matrix *,
    double *);
#if defined(__CUDA) || defined(__ROCM)
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::init_td(
    UnitCell *, const Input_para &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::prepare_init_hamilt(const UnitCell &);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::prep_td_step(int);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::sample_endpoint(
    UnitCell &, bool, bool);
template void ESolver_KS_PW_TDDFT<std::complex<float>, base_device::DEVICE_GPU>::finish_ions(
    UnitCell *,
    int,
    ModuleBase::matrix *,
    double *);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::init_td(
    UnitCell *, const Input_para &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::prepare_init_hamilt(const UnitCell &);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::prep_td_step(int);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::sample_endpoint(
    UnitCell &, bool, bool);
template void ESolver_KS_PW_TDDFT<std::complex<double>, base_device::DEVICE_GPU>::finish_ions(
    UnitCell *,
    int,
    ModuleBase::matrix *,
    double *);
#endif
} // namespace ModuleESolver
