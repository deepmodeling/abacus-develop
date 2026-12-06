#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_H

#include "gint_info.h"
#include <vector>

namespace ModuleGint
{
// Redistribute all spin components once. The returned grid containers own their values.
std::vector<HContainer<double>> prepare_grid_dm(const GintInfo &info,
                                                const std::vector<HContainer<double> *> &dm_2d, int nspin);
void cal_gint_rho_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint,
                        double **rho, bool is_dm_symm);
} // namespace ModuleGint

#endif
