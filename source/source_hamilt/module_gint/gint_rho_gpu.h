#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H

#include "gint_dm_layout.h"
#include "gint_info.h"
#include <vector>

namespace ModuleGint
{
template <typename Real>
void cal_rho_gpu(const GintInfo &info, const GridDmLayout &dm_layout,
                 const std::vector<const Real *> &dm_values, double **rho, bool is_dm_symm);
// Device pointers on info's CUDA device, ready for contraction.
template <typename Real>
void cal_rho_gpu_device(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const Real *> &dm_values_device, double **rho, bool is_dm_symm);
} // namespace ModuleGint

#endif
