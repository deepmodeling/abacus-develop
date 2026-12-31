#ifndef FORCE_RT_OVERLAP_H
#define FORCE_RT_OVERLAP_H

#include "source_base/complexmatrix.h"
#include "source_cell/klist.h"
#include "source_hamilt/hamilt.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/module_rt/td_info.h"

#include <vector>

namespace module_rt
{
// One k-point pass for the directed force and, when needed, the conventional Hermitian EDM.
template <typename T>
void cal_foverlap_rt(ModuleBase::matrix* force,
                     std::vector<ModuleBase::ComplexMatrix>* edm,
                     const module_dm::DensityMatrix<T, double>& dm,
                     hamilt::Hamilt<T>& hamiltonian,
                     const K_Vectors& kv,
                     const UnitCell& ucell,
                     const TD_info& td_state);
} // namespace module_rt

#endif
