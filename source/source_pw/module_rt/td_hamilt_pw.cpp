#include "source_pw/module_rt/td_hamilt_pw.h"

namespace pw
{
template <typename T, typename Device>
TDHamiltPW<T, Device>::TDHamiltPW(
    hamilt::HamiltPW<T, Device> *hamilt, const ModulePW::PW_Basis_K &basis, const bool &motion)
    : op_(hamilt, &basis), motion_(motion)
{
    // Keep RT-specific operator discovery and borrowing inside this adapter to the common Hamiltonian.
    for (hamilt::Operator<T, Device> *term = hamilt->ops; term != nullptr; term = term->next_op)
    {
        if (term->get_cal_type() == hamilt::calculation_type::pw_veff)
        {
            veff_ = static_cast<hamilt::Veff<hamilt::OperatorPW<T, Device>> *>(term);
        }
        else if (term->get_cal_type() == hamilt::calculation_type::pw_ekinetic_td)
        {
            kinetic_ = static_cast<hamilt::TDEkineticPW<T, Device> *>(term);
        }
        else if (term->get_cal_type() == hamilt::calculation_type::pw_nonlocal)
        {
            nonlocal_ = dynamic_cast<hamilt::TDNonlocalPW<T, Device> *>(term);
            if (nonlocal_ == nullptr)
            {
                ModuleBase::WARNING_QUIT("TDHamiltPW", "An RT Hamiltonian requires the TD nonlocal operator.");
            }
        }
    }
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
        nonlocal_->bind(vecpot_ha, vel, tau);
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
    return nonlocal_ == nullptr ? nullptr : &nonlocal_->projectors();
}

template <typename T, typename Device>
const T *TDHamiltPW<T, Device>::projections() const
{
    return nonlocal_ == nullptr ? nullptr : nonlocal_->projections();
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::update_k(int ik)
{
    // Select cached projectors and the current local potential for this k point.
    op_.update_k(ik);
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::hpsi(
    const T *x,
    T *hx,
    int ld,
    int bands) const
{
    op_.hpsi(x, hx, ld, bands);
}

template <typename T, typename Device>
void TDHamiltPW<T, Device>::spsi(
    const T *x,
    T *sx,
    int ld,
    int bands) const
{
    op_.spsi(x, sx, ld, bands);
}

template class TDHamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class TDHamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDHamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
template class TDHamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace pw
