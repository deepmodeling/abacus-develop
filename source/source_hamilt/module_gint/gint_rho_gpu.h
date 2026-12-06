#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H

#include "gint.h"
#include "gint_dm_layout.h"
#include <vector>

namespace ModuleGint
{

class Gint_rho_gpu : public Gint
{
  public:
    Gint_rho_gpu(
        const GintInfo &info,
        const GridDmLayout &dm_layout,
        const std::vector<const double *> &dm_values,
        double **rho,
        bool is_dm_symm)
        : Gint(info), dm_layout_(dm_layout), dm_values_(dm_values), rho_(rho), is_dm_symm_(is_dm_symm)
    {
    }

    void cal_gint();
    // Borrow fp64 DMs already uploaded to this grid's CUDA device.
    void cal_gint_device(const std::vector<const double *> &dm_device) const;

  private:
    template <typename Real>
    void cal_gint_impl_(const std::vector<const Real *> &dm_values) const;
    template <typename Real>
    void cal_rho_(const std::vector<const Real *> &dm_device) const;

    const GridDmLayout dm_layout_;
    const std::vector<const double *> &dm_values_;
    double **rho_;
    const bool is_dm_symm_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H
