#ifndef TD_ENDPOINT_PW_H
#define TD_ENDPOINT_PW_H

#include "source_estate/elecstate_pw.h"
#include "source_pw/module_rt/td_hamilt_pw.h"
#include "source_pw/module_rt/td_orbital_ops.h"
#include "source_pw/module_rt/td_pi_sample.h"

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
    int iter,
    bool do_orth);

//! Prepare orbital density and its potential once for each retained electronic interval.
template <typename T, typename Device>
void prep_td_rho(const psi::Psi<T, Device> &current,
                 elecstate::ElecStatePW<T, Device> *estate,
                 Charge *charge,
                 UnitCell *cell,
                 const ModulePW::PW_Basis &rhod,
                 const bool &rho_ready,
                 const int &nspin,
                 const int &imp_sol);

/** @brief Compute endpoint band and KS energies, sampling Pi derivatives when requested.
 * @param[in] current Retained endpoint orbitals, with fixed coefficients and occupations.
 * @param[in,out] estate Electronic density-dependent energies and effective potential.
 * @param[in] cell Endpoint geometry and nuclear velocities.
 * @param[in,out] hamilt Endpoint operator bindings and projector workspace.
 * @param[in,out] orbitals Band-energy workspace.
 * @param[in,out] pi_sample Shared nuclear Pi derivatives and orbital projections.
 */
template <typename T, typename Device>
void cal_end_ks(
    const psi::Psi<T, Device> &current,
    elecstate::ElecStatePW<T, Device> *estate,
    const UnitCell &cell,
    TDHamiltPW<T, Device> *hamilt,
    hsolver::TDOrbOps<T, Device> *orbitals,
    const ModulePW::PW_Basis_K &basis,
    const ModuleBase::Vector3<double> &vecpot,
    const std::vector<ModuleBase::Vector3<double>> &ion_vel,
    TDPiSamplePW<typename GetTypeReal<T>::type, Device> *pi_sample,
    const bool &need_products,
    const bool &need_inertia,
    const bool &need_grad,
    const ModuleBase::Vector3<double> &nl_a,
    const ModuleBase::Vector3<double> &adot,
    pseudopot_cell_vnl *pp,
    const int &imp_sol,
    const bool &sc_mag,
    const int &dft_u,
    const std::string &assume_iso);
} // namespace pw
#endif
