#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_GPU_H

#include "gint.h"
#include "gint_info.h"
#include "source_base/matrix.h"
#include "source_hamilt/module_gint/kernel/cuda_mem_wrapper.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <memory>
#include <vector>

namespace ModuleGint
{

class Gint_fvl_gpu : public Gint
{
  public:
    Gint_fvl_gpu(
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

    void transfer_cpu_to_gpu_();
    void transfer_gpu_to_cpu_();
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

    // GPU memory
    std::vector<CudaMemWrapper<double>> vr_eff_d_vec_;
    std::vector<CudaMemWrapper<double>> dm_gint_d_vec_;
    CudaMemWrapper<double> fvl_d_;
    CudaMemWrapper<double> svl_d_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_FVL_GPU_H
