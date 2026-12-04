#ifndef TD_PI_SAMPLE_H
#define TD_PI_SAMPLE_H
#include "source_estate/module_pot/td_field_manager.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_pwdft/proj_derivs_pw.h"
#include "source_pw/module_rt/td_hamilt_pw.h"
#include "source_pw/module_rt/td_ion_pi_pw.h"
#include "source_pw/module_rt/td_orbital_ops.h"

namespace pw
{
//! Sample nuclear Pi derivatives with shared orbital projections and optional band energies.
template <typename Real, typename Device>
class TDPiSamplePW
{
  public:
    using Complex = std::complex<Real>;

    //! Clear borrowed products and release their projector protection together.
    void clear_sample(TDHamiltPW<Complex, Device> *hamilt);

    //! Borrow completed Pi derivatives; nullptr requests sampling of the missing order.
    const PiDerivs *pi_derivs(const bool &need_inertia) const
    {
        return ready_ && (!need_inertia || derivs_.hess.nr > 0) ? &derivs_ : nullptr;
    }

    //! Borrow products until the next endpoint evaluation or invalidation.
    const hamilt::NLOrbData<Real, Device> &orb_data() const { return orbs_; }

    /**
     * @brief Bind the supplied endpoint and compute Pi and requested inertia derivatives.
     * The same k-point traversal prepares shared orbital projections and optional band energies.
     * @param[in] cell Atomic geometry and pseudopotentials.
     * @param[in] basis Wavefunction plane-wave basis.
     * @param[in] kv K-point spin indices.
     * @param[in,out] pp Nonlocal projectors and radial-table caches.
     * @param[in] psi Electronic wavefunctions.
     * @param[in] wg Occupations including k-point weights, indexed by (k point, band).
     * @param[in] field External field at the sampled endpoint, in Hartree atomic units.
     * @param[in] vg_nl Nonlocal vector-potential coupling mode.
     * @param[in] nl_motion Enable nuclear velocity phases.
     * @param[in] veff Effective potential for the supplied orbitals and accepted density.
     * @param[in] need_inertia Request Q and g in dPi/dt = g + Q*a_ion, where a_ion is ionic acceleration.
     * @param[in] need_grad Request momentum-gradient overlaps for current observables.
     * @param[in,out] hamilt Endpoint Hamiltonian and sampled projectors.
     * @param[in,out] orbitals Shared band-product workspace.
     * @param[out] energies Optional endpoint band energies; nullptr retains the existing values.
     * @return Borrowed Pi and requested inertia derivatives, valid until the next evaluation or invalidation.
     */
    const PiDerivs &cal_pi(
        const UnitCell &cell,
        const ModulePW::PW_Basis_K &basis,
        const K_Vectors &kv,
        pseudopot_cell_vnl *pp,
        const psi::Psi<Complex, Device> &psi,
        const ModuleBase::matrix &wg,
        const elecstate::TDFieldManager &field,
        const int &vg_nl,
        const bool &nl_motion,
        const Real *veff,
        const bool &need_inertia,
        const bool &need_grad,
        TDHamiltPW<Complex, Device> *hamilt,
        hsolver::TDOrbOps<Complex, Device> *orbitals,
        ModuleBase::matrix *energies);

  private:
    ct::Tensor hpsi_;
    ct::Tensor deriv_;
    hamilt::ProjectorDerivs<Real, Device> grad_;
    hamilt::VelocityWorkspace<Real, Device> work_;
    hamilt::NLOrbData<Real, Device> orbs_;
    TDIonPiPW<Real, Device> pi_;
    PiDerivs derivs_;
    bool ready_ = false;
};
} // namespace pw
#endif
