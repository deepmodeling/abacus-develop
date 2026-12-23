#ifndef PW_TD_ION_PI_PW_H
#define PW_TD_ION_PI_PW_H
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_pwdft/velocity_workspace.h"

namespace pw
{
//! Nuclear velocity derivative and its instantaneous acceleration equation.
struct PiDerivs
{
    ModuleBase::matrix pi;
    ModuleBase::matrix hess;
    ModuleBase::matrix rate;
};

//! Accumulate nuclear derivatives from explicitly supplied endpoint products.
template <typename Real, typename Device>
class TDIonPiPW
{
  public:
    using Complex = std::complex<Real>;

    TDIonPiPW(const ModulePW::PW_Basis_K &basis, const pseudopot_cell_vnl &pp) : basis_(basis), pp_(pp) {}

    //! Prepare the atomic offsets and derivative sums for a new set of orbitals.
    void begin(
        const UnitCell &cell,
        const std::vector<ModuleBase::Vector3<double>> &ion_vel,
        const ModuleBase::matrix &wg,
        bool need_inertia);

    /** @brief Accumulate the active k point. The Hamiltonian image is in Ry.
     * @param[in,out] grad Three gradient blocks followed, for inertia, by six Hessian blocks
     * reused internally for translation-phase derivatives.
     */
    void accum_k(
        const UnitCell &cell,
        int spin,
        const psi::Psi<Complex, Device> &wave,
        const Complex *hp,
        const hamilt::NLOrbData &orbs,
        Complex *grad);

    //! Reduce nuclear derivatives and include the external-field rate.
    PiDerivs reduce_pi(const UnitCell &cell, const ModuleBase::Vector3<double> &adot);

  private:
    const ModulePW::PW_Basis_K &basis_;
    const pseudopot_cell_vnl &pp_;
    bool inertia_ = false;
    bool phase_rate_ = false;
    ct::Tensor offsets_;
    ct::Tensor weights_;
    ct::Tensor sums_;
    ct::Tensor phase_q_;
    ct::Tensor phase_vel_;
    std::vector<int> host_off_;
    std::vector<Real> phase_host_;
    hamilt::VelocityWorkspace<Real, Device> h_work_;
    hamilt::VelocityWorkspace<Real, Device> r_work_;
    hamilt::VelocityWorkspace<Real, Device> q_work_;
};
} // namespace pw
#endif
