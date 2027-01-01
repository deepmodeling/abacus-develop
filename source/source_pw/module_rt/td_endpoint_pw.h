#ifndef TD_ENDPOINT_PW_H
#define TD_ENDPOINT_PW_H

#include "source_cell/klist.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_pw/module_pwdft/elecstate_pw.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_rt/td_hamilt_pw.h"
#include "source_pw/module_rt/td_ion_pi_pw.h"
#include "source_pw/module_rt/td_obs_pw.h"
#include "source_pw/module_rt/td_orbital_ops.h"

#include <array>
#include <complex>
#include <functional>
#include <vector>

namespace pw
{
/** @brief Clean initial orbitals and rebuild occupations and density if orthogonalization changes them. */
template <typename T, typename Device>
void orth_init_pw(
    hsolver::TDOrbOps<T, Device> &orbitals,
    hsolver::HSOperator<T, Device> &op,
    psi::Psi<T, Device> &current,
    elecstate::ElecStatePW<T, Device> &estate,
    Charge &charge,
    UnitCell &cell,
    const ModulePW::PW_Basis &rhod,
    int nspin,
    int nbands,
    int iter);

//! Prepare orbital density and its potential once for each retained electronic interval.
template <typename T, typename Device>
void prep_td_rho(
    const psi::Psi<T, Device> &current,
    elecstate::ElecStatePW<T, Device> *estate,
    Charge *charge,
    UnitCell *cell,
    const ModulePW::PW_Basis &rhod,
    const bool &rho_ready,
    const int &nspin,
    const int &imp_sol);

//! Results for one set of orbitals, field and ionic velocities.
struct TDEndpointResult
{
    hamilt::NLOrbData nl;
    PiDerivs nuclear;
    bool has_orb_deriv = false;
    //! Occupation-weighted squared norms in Schrödinger and parallel transport gauges.
    std::array<double, 2> orb_deriv{};
};

//! Evaluate retained orbitals using reusable workspaces. Each call produces an independent endpoint.
template <typename T, typename Device>
class TDEndpointPW
{
  private:
    using Real = typename T::value_type;
    const elecstate::TDFieldManager &field_;
    hsolver::TDOrbOps<T, Device> &orbitals_;
    const Input_para &input_;
    const bool currents_;
    const bool torque_;
    hamilt::NLOrbProjector<Real, Device> projector_;
    TDIonPiPW<Real, Device> pi_;

  public:
    TDEndpointPW(
        const ModulePW::PW_Basis_K &basis,
        pseudopot_cell_vnl &pp,
        const elecstate::TDFieldManager &field,
        hsolver::TDOrbOps<T, Device> &orbitals,
        const Input_para &input,
        const CurrentRequest &currents);

    //! Preserve the converged initial SCF spectrum unless the endpoint energy needs rebuilding.
    TDEndpointResult sample(
        const UnitCell &cell,
        TDHamiltPW<T, Device> &op,
        const psi::Psi<T, Device> &wave,
        elecstate::ElecState *estate,
        bool rebuild_energy,
        bool need_force);

    //! Deliver one matrix at a time on rank zero, in global order with zero-based k and spin indices.
    void for_each_eij(
        TDHamiltPW<T, Device> &op,
        const psi::Psi<T, Device> &current,
        const K_Vectors &kv,
        const std::function<void(int, int, const std::vector<std::complex<double>> &)> &consume);
};

} // namespace pw
#endif
