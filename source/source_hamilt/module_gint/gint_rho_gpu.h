#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H

#include "gint.h"
#include "gint_info.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <memory>
#include <vector>

namespace ModuleGint
{

class Gint_rho_gpu : public Gint
{
  public:
    Gint_rho_gpu(
        const GintInfo &info,
        const std::vector<HContainer<double> *> &dm_vec,
        const int nspin,
        double **rho,
        bool is_dm_symm)
        : Gint(info), dm_vec_(dm_vec), nspin_(nspin), rho_(rho), is_dm_symm_(is_dm_symm)
    {
    }

    void cal_gint();

  private:
    template <typename Real>
    void cal_gint_impl_();

    // input
    const std::vector<HContainer<double> *> dm_vec_;
    const int nspin_;

    // if true, it means the DMR matrix is symmetric,
    // which leads to faster computations compared to the asymmetric case.
    const bool is_dm_symm_;

    // output
    double **rho_ = nullptr;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_RHO_GPU_H
