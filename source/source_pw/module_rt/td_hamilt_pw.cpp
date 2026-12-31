#include "source_pw/module_rt/td_hamilt_pw.h"
#include "source_pw/module_rt/td_pw.h"

namespace pw
{
template <typename T, typename Device>
TDHamiltPW<T, Device>::TDHamiltPW(
    hamilt::Hamilt<T, Device> *hamilt,
    const ModulePW::PW_Basis_K &basis,
    const Input_para &input,
    hamilt::Veff<hamilt::OperatorPW<T, Device>> *veff,
    hamilt::TDEkineticPW<T, Device> *kinetic,
    hamilt::TDNonlocalPW<T, Device> *nonlocal)
    : hamilt::HamiltHSOperator<T, Device>(hamilt, &basis), veff_(veff), kinetic_(kinetic), nonlocal_(nonlocal),
      motion_(input.td_nl_motion), coupling_(input.td_vg_nl)
{
}

template <typename T, typename Device>
ModuleBase::Vector3<double> TDHamiltPW<T, Device>::nl_shift_rate(const elecstate::TDFieldManager &field) const
{
    return field.gauge() == 1 ? coupling_.shift_rate(field.efield_ha()) : ModuleBase::Vector3<double>{0.0, 0.0, 0.0};
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::prepare_interval(
    const UnitCell &cell,
    pseudopot_cell_vnl *pp,
    double qmax,
    const Real *veff,
    const elecstate::TDFieldManager &field,
    const unitcell::IonicState &left,
    const unitcell::IonicState &sample)
{
    const std::vector<ModuleBase::Vector3<double>> vel = td_ion_vel(cell, motion_);
    const double amax = coupling_.max_shift(field.A_left_ha(), field.A_right_ha(), field.A_prop_ha());
    const double bound = td_sample_bound(qmax, amax, vel, sample, left, motion_ && !left.atoms.empty());
    pp->ensure_vnl_range(cell, bound);
    bind(veff, field.A_right_ha(), vel, unitcell::cell_positions(cell));
}

template <typename T, typename Device>
hamilt::NLOrbData TDHamiltPW<T, Device>::bind_endpoint(
    const UnitCell &cell, const Real *veff, const ModuleBase::Vector3<double> &a)
{
    hamilt::NLOrbData nl = hamilt::NLOrbData::sample(coupling_, a, td_ion_vel(cell, motion_));
    bind(veff, a, nl.velocities(), unitcell::cell_positions(cell));
    return nl;
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::bind(
    const Real *veff,
    const ModuleBase::Vector3<double> &vecpot_ha,
    const std::vector<ModuleBase::Vector3<double>> &vel,
    const std::vector<ModuleBase::Vector3<double>> &tau)
{
    if (veff_ != nullptr)
    {
        veff_->set_veff(veff);
    }
    if (kinetic_ != nullptr)
    {
        kinetic_->set_A_ha(vecpot_ha);
    }
    if (nonlocal_ != nullptr)
    {
        nonlocal_->bind(coupling_.hamilt_shift(vecpot_ha), vel, tau);
    }
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::bind_sample(
    const Real *veff, const ModuleBase::Vector3<double> &vecpot_ha, const unitcell::IonicState &state)
{
    // Sampled projectors own their geometry while the shared cell stays at the right endpoint.
    std::vector<ModuleBase::Vector3<double>> tau;
    tau.reserve(state.atoms.size());
    for (const unitcell::IonicAtom &atom : state.atoms)
    {
        tau.push_back(atom.frac * state.lattice);
    }

    // Extract velocities from this propagation sample so the projector phase follows the sampled ionic path.
    std::vector<ModuleBase::Vector3<double>> vel;
    if (motion_)
    {
        vel.reserve(state.atoms.size());
        for (const unitcell::IonicAtom &atom : state.atoms)
        {
            vel.push_back(atom.velocity);
        }
    }

    bind(veff, vecpot_ha, vel, tau);
}

template <typename T, typename Device>
hamilt::NLProjPW<typename TDHamiltPW<T, Device>::Real, Device> *TDHamiltPW<T, Device>::projectors() const
{
    return nonlocal_ == nullptr ? nullptr : nonlocal_->projectors();
}

template <typename T, typename Device>
const T *TDHamiltPW<T, Device>::projections() const
{
    return nonlocal_ == nullptr ? nullptr : nonlocal_->projections();
}

template class TDHamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class TDHamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDHamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
template class TDHamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace pw
