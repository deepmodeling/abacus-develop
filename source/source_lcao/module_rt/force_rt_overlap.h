#ifndef FORCE_RT_OVERLAP_H
#define FORCE_RT_OVERLAP_H

#include "source_base/matrix.h"
#include "source_cell/klist.h"
#include "source_hamilt/hamilt.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/module_rt/td_info.h"

namespace module_rt
{
// Contract the full product with ket derivatives one k-point at a time.
template <typename T>
void cal_foverlap_rt(ModuleBase::matrix& force,
                     const module_dm::DensityMatrix<T, double>& dm,
                     hamilt::Hamilt<T>& hamiltonian,
                     const K_Vectors& kv,
                     const UnitCell& ucell,
                     const TD_info& td_state);
} // namespace module_rt

#endif
