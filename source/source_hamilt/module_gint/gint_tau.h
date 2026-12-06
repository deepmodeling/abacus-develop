#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_H

#include "gint.h"
#include "gint_dm_layout.h"
#include <vector>

namespace ModuleGint
{

class Gint_tau : public Gint
{
  public:
    Gint_tau(
        const GintInfo &info,
        const GridDmLayout &dm_layout,
        const std::vector<const double *> &dm_values,
        double **kin,
        bool is_dm_symm)
        : Gint(info), dm_layout_(dm_layout), dm_values_(dm_values), kin_(kin), is_dm_symm_(is_dm_symm)
    {
    }

    void cal_gint();

  private:
    const GridDmLayout dm_layout_;
    const std::vector<const double *> &dm_values_;
    double **kin_;
    const bool is_dm_symm_;
};

void cal_gint_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &dm_values, double **tau, bool is_dm_symm);
void cal_gint_rho_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                            const std::vector<const double *> &dm_values, double **rho, double **tau, bool is_dm_symm);
} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_H
