#ifndef PW_TD_HAMILT_PW_H
#define PW_TD_HAMILT_PW_H
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_pw/module_pwdft/hamilt_pw.h"

#include "source_cell/ionic_state.h"
#include "source_pw/module_pwdft/op_pw_veff.h"
#include "source_pw/module_rt/op_pw_ekin_td.h"
#include "source_pw/module_rt/op_pw_nl_td.h"

namespace pw
{
/** @brief A call-scoped PW sample selecting immutable nonlocal projectors. */
template <typename T, typename Device>
class TDHamiltPW final : public hsolver::HSOperator<T, Device>
{
  public:
    using Real = typename T::value_type;

    TDHamiltPW(hamilt::HamiltPW<T, Device> *hamilt, const ModulePW::PW_Basis_K &basis, const bool &motion);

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

    void update_k(int ik) override;

    void hpsi(
        const T *x,
        T *hx,
        int ld,
        int bands) const override;

    void spsi(
        const T *x,
        T *sx,
        int ld,
        int bands) const override;

  private:
    hamilt::Veff<hamilt::OperatorPW<T, Device>> *veff_ = nullptr;
    hamilt::TDEkineticPW<T, Device> *kinetic_ = nullptr;
    hamilt::TDNonlocalPW<T, Device> *nonlocal_ = nullptr;
    hamilt::HamiltHSOperator<T, Device> op_;
    const bool motion_;
};
} // namespace pw
#endif
