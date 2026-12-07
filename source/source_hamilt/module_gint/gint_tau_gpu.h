#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_GPU_H

#include "gint.h"
#include "gint_dm_layout.h"
#include "kernel/cuda_mem_wrapper.h"
#include <vector>

namespace ModuleGint
{

class Gint_tau_gpu : public Gint
{
  public:
    Gint_tau_gpu(
        const GintInfo &info,
        const GridDmLayout &dm_layout,
        const std::vector<const double *> &dm_values,
        double **kin,
        bool is_dm_symm)
        : Gint(info), dm_layout_(dm_layout), dm_values_(dm_values), kin_(kin), is_dm_symm_(is_dm_symm)
    {
    }

    void cal_gint();
    // Also evaluate fp64 rho from the same uploaded density matrices.
    void cal_gint(double **rho);

  private:
    void transfer_cpu_to_gpu_();
    void transfer_gpu_to_cpu_();
    void cal_tau_();

    const GridDmLayout dm_layout_;
    const std::vector<const double *> &dm_values_;
    double **kin_;
    const bool is_dm_symm_;
    std::vector<CudaMemWrapper<double>> dm_gint_d_vec_;
    std::vector<CudaMemWrapper<double>> kin_d_vec_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_TAU_GPU_H
