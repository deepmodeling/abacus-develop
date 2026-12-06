#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_H

#include "gint.h"
#include "gint_info.h"
#include "source_base/matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <memory>
#include <vector>

namespace ModuleGint
{

class Gint_fvl : public Gint
{
  public:
    Gint_fvl(
        const GintInfo &info,
        const HContainer<double> &dm_layout,
        const std::vector<const double *> &vr_eff,
        const std::vector<const double *> &dm_values,
        const bool isforce,
        const bool isstress,
        ModuleBase::matrix *fvl,
        ModuleBase::matrix *svl)
        : Gint(info), dm_layout_(dm_layout), vr_eff_(vr_eff), dm_values_(dm_values),
          isforce_(isforce), isstress_(isstress), fvl_(fvl), svl_(svl)
    {
        dr3_ = info.get_mgrid_volume();
    }

    void cal_gint();

  private:

    // input
    const HContainer<double> &dm_layout_;
    const std::vector<const double *> &vr_eff_;
    const std::vector<const double *> &dm_values_;
    const bool isforce_;
    const bool isstress_;

    // output
    ModuleBase::matrix *fvl_;
    ModuleBase::matrix *svl_;

    double dr3_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_H
