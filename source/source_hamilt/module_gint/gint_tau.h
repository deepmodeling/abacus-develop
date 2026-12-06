#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_H

#include "gint_info.h"
#include <vector>

namespace ModuleGint
{
void cal_tau_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint, double **kin);
} // namespace ModuleGint

#endif
