#ifndef PW_TD_HAMILT_PW_H
#define PW_TD_HAMILT_PW_H
#include "source_hamilt/hamilt.h"
#include "source_hamilt/hamilt_hs_adapter.h"

#include "source_cell/ionic_state.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_pwdft/op_pw_veff.h"
#include "source_pw/module_rt/op_pw_ekin_td.h"
#include "source_pw/module_rt/op_pw_nl_td.h"

namespace pw
{
/** @brief Real-time view owned by HamiltPW. The operator chain owns the individual terms. */
template <typename T, typename Device>
class TDHamiltPW final : public hamilt::HamiltHSOperator<T, Device>
{
  public:
    using Real = typename GetTypeReal<T>::type;

    TDHamiltPW(
        hamilt::Hamilt<T, Device> *hamilt,
        const ModulePW::PW_Basis_K &basis,
        const Input_para &input,
        hamilt::Veff<hamilt::OperatorPW<T, Device>> *veff,
        hamilt::TDEkineticPW<T, Device> *kinetic,
        hamilt::TDNonlocalPW<T, Device> *nonlocal);

    //! The initial diagonalization can select a k point through another view of the same chain.
    int current_k() const { return this->hm_->ops->get_ik(); }

    //! Time derivative of the nonlocal momentum shift in Hartree units.
    ModuleBase::Vector3<double> nl_shift_rate(const elecstate::TDFieldManager &field) const;

    //! Extend the radial table for all samples of the trial interval before applying H.
    void prepare_interval(
        const UnitCell &cell,
        pseudopot_cell_vnl *pp,
        double qmax,
        const Real *veff,
        const elecstate::TDFieldManager &field,
        const unitcell::IonicState &left,
        const unitcell::IonicState &sample);

    //! Bind the physical endpoint and return its nonlocal operator for projections and forces.
    hamilt::NLOrbData bind_endpoint(const UnitCell &cell, const Real *veff, const ModuleBase::Vector3<double> &a);

    /** @brief Bind a potential, Hartree-unit field and velocities, and Cartesian positions in units of lat0.
     * The caller retains the potential buffer for subsequent Hamiltonian applications.
     */
    void bind(
        const Real *veff,
        const ModuleBase::Vector3<double> &vecpot_ha,
        const std::vector<ModuleBase::Vector3<double>> &vel,
        const std::vector<ModuleBase::Vector3<double>> &tau);

    //! Extract sampled coordinates and enabled velocity phases, then bind the operator state.
    void bind_sample(const Real *veff, const ModuleBase::Vector3<double> &vecpot_ha, const unitcell::IonicState &state);

    //! Borrow the nonlocal operator's cache; nullptr denotes a Hamiltonian without that term.
    hamilt::NLProjPW<Real, Device> *projectors() const;

    //! Borrow overlaps from the immediately preceding Hamiltonian action, until the next action.
    const T *projections() const;

  private:
    hamilt::Veff<hamilt::OperatorPW<T, Device>> *veff_ = nullptr;
    hamilt::TDEkineticPW<T, Device> *kinetic_ = nullptr;
    hamilt::TDNonlocalPW<T, Device> *nonlocal_ = nullptr;
    const bool motion_;
    const hamilt::NLCoupling coupling_;
};
} // namespace pw
#endif
