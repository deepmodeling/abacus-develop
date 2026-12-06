#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_H

#include "gint.h"
#include "gint_dm_layout.h"
#include <vector>

namespace ModuleGint
{

class Gint_rho : public Gint
{
  public:
    Gint_rho(
        const GintInfo &info,
        const GridDmLayout &dm_layout,
        const std::vector<const double *> &dm_values,
        double **rho,
        bool is_dm_symm)
        : Gint(info), dm_layout_(dm_layout), dm_values_(dm_values), rho_(rho), is_dm_symm_(is_dm_symm)
    {
    }

    void cal_gint();

  private:
    template <typename Real>
    void cal_rho_(const std::vector<const Real *> &dm_values) const;

    const GridDmLayout dm_layout_;
    const std::vector<const double *> &dm_values_;
    double **rho_;
    const bool is_dm_symm_;
};

// Convert the borrowed fp64 DMs only when rho is evaluated in single precision.
std::vector<const float *> float_dm_values(const GridDmLayout &dm_layout,
                                           const std::vector<const double *> &dm_values,
                                           std::vector<std::vector<float>> &storage);

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_H
