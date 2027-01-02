#ifndef FORCE_RT_MOVING_H
#define FORCE_RT_MOVING_H

#include "source_base/matrix.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/hamilt.h"
#include "td_info.h"

#include <complex>

namespace module_rt
{

/// Add the momentum-conserving (MC) terms in Ry/bohr to the reduced overlap force.
/// Requires an active moving gauge and derivatives prepared for the current geometry.
void cal_foverlap_moving(ModuleBase::matrix& foverlap,
                         const module_dm::DensityMatrix<std::complex<double>, double>& dm,
                         hamilt::Hamilt<std::complex<double>>& hamiltonian,
                         const K_Vectors& kv,
                         const UnitCell& ucell,
                         const TD_info& td_info);

/// Guard the real-valued instantiation of the LCAO force driver.
void cal_foverlap_moving(ModuleBase::matrix& foverlap,
                         const module_dm::DensityMatrix<double, double>& dm,
                         hamilt::Hamilt<double>& hamiltonian,
                         const K_Vectors& kv,
                         const UnitCell& ucell,
                         const TD_info& td_info);

} // namespace module_rt

#endif // FORCE_RT_MOVING_H
