#ifndef TD_CURRENTS_PW_H
#define TD_CURRENTS_PW_H

#include "source_estate/elecstate.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_pwdft/op_pw_vel.h"
#include "source_pw/module_rt/td_obs_pw.h"

#include <complex>
#include <memory>
#include <vector>

namespace pw
{
/** @brief Charge and spin currents sharing one velocity action per k point. */
template <typename Real, typename Device>
class TDCurrentPW
{
  private:
    using Complex = std::complex<Real>;
    const UnitCell *cell_ = nullptr;
    const ModulePW::PW_Basis_K *basis_ = nullptr;
    const K_Vectors *kv_ = nullptr;
    pseudopot_cell_vnl *pp_ = nullptr;
    std::unique_ptr<hamilt::Velocity<Real, Device>> vel_;
    ct::Tensor vpsi_;
    ct::Tensor dots_;
    std::vector<Complex> diag_;
    std::vector<Complex> cross_;
    ct::Tensor nl_dots_;
    std::vector<double> nl_host_;

    void add_nl_current(
        const hamilt::NLOrbData<Real, Device> &orbs,
        const int &ik,
        const ModuleBase::matrix &weights,
        const CurrentRequest &request,
        TDCurrentResult *result);

  public:
    /** @brief Bind once; dependencies must outlive this object and retain their layout.
     * Ionic positions may change after the caller updates the structure factors.
     */
    void initialize(
        const UnitCell &cell,
        const ModulePW::PW_Basis_K &basis,
        const K_Vectors &kv,
        pseudopot_cell_vnl &pp);
    /** @brief Compute requested charge and spin currents on all ranks, restoring the wavefunction's k-point cursor.
     * Spin current requires npol=2; requests must agree across ranks.
     * @param a Kinetic momentum shift, in Hartree atomic units.
     * @param nonlocal_a Nonlocal projector momentum shift, in Hartree atomic units.
     */
    TDCurrentResult cal_current(
        const psi::Psi<Complex, Device> &psi,
        const elecstate::ElecState &state,
        const ModuleBase::Vector3<double> &a,
        const ModuleBase::Vector3<double> &nonlocal_a,
        const std::vector<ModuleBase::Vector3<double>> &ion_vel,
        const CurrentRequest &request,
        const hamilt::NLOrbData<Real, Device> *nl_orbs);
};
} // namespace pw
#endif
