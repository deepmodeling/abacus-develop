#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_GPU_H

#include "gint_info.h"
#include <vector>

namespace ModuleGint
{
// If rho is supplied, both fp64 kernels consume the same uploaded DM.
void cal_tau_gpu_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint,
                       double **kin, double **rho);
} // namespace ModuleGint

#endif
