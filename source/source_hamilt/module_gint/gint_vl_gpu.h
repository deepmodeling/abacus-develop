#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_VL_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_VL_GPU_H

#include "gint.h"
#include "gint_info.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <memory>
#include <vector>

namespace ModuleGint
{

class Gint_vl_gpu : public Gint
{
  public:
    Gint_vl_gpu(const GintInfo &info, const double *vr_eff, const HContainer<double> &hr_layout, double *hr_values)
        : Gint(info), vr_eff_(vr_eff), hr_layout_(hr_layout), hr_values_(hr_values)
    {
        dr3_ = info.get_mgrid_volume();
    }

    void cal_gint();

  private:
    template <typename Real>
    void cal_gint_impl_();

    // input
    const double *vr_eff_ = nullptr;

    // output
    const HContainer<double> &hr_layout_;
    double *hr_values_;

    // Intermediate variables
    double dr3_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_VL_GPU_H
