#ifndef STO_CALRHO_H
#define STO_CALRHO_H

#include "sto_iter.h"

#include <fstream>

/**
 * @brief Accumulate the stochastic charge density into the elecstate.
 *
 * Free-function form of Stochastic_Iter::cal_storho; pes->rho is temporarily
 * redirected to stack storage on the CPU double path and restored afterwards.
 */
template <typename T, typename Device>
void cal_storho(
    const UnitCell &ucell,
    Stochastic_WF<T, Device> &stowf,
    elecstate::ElecStatePW<T, Device> *pes,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *pkv,
    const int *nchip,
    const Device *ctx,
    const double targetne,
    const double KS_ne,
    const int nspin,
    const bool has_ks,
    const int kpar,
    const int bndpar,
    const bool all_ks_run,
    std::ofstream &ofs_running);

#endif // STO_CALRHO_H
