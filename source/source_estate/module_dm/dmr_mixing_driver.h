#ifndef DMR_MIXING_DRIVER_H
#define DMR_MIXING_DRIVER_H

#include "source_estate/module_charge/chg_mix.h"
#include "source_estate/module_dm/density_matrix.h"

namespace module_dm
{
// LCAO coordination only; Charge_Mixing retains strategy/history ownership.
// The raw numerical kernels in dmr_mixing.h remain independently testable.
template <typename TK>
void prepare_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    Charge_Mixing &chgmix,
    bool mixing_restarted,
    bool mixing_dmr);
template <typename TK>
void save_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    const Charge_Mixing &chgmix,
    double mixing_restart,
    bool mixing_dmr);
template <typename TK>
void finish_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    Charge_Mixing &chgmix,
    double mixing_restart,
    bool mixing_dmr);
} // namespace module_dm

#endif
