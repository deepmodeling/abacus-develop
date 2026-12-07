#include "gint_rho.h"
#include "gint_common.h"
#include "phi_operator.h"
#include "source_base/timer.h"
#include "gint_interface.h"
#ifdef __CUDA
#include "gint_rho_gpu.h"
#endif

namespace ModuleGint
{

std::vector<const float *> float_dm_values(const GridDmLayout &dm_layout,
                                           const std::vector<const double *> &dm_values,
                                           std::vector<std::vector<float>> &storage)
{
    const std::size_t nnr = dm_layout.get_nnr();
    storage.resize(dm_values.size());
    std::vector<const float *> data(dm_values.size());
    for (std::size_t is = 0; is < dm_values.size(); ++is)
    {
        if (nnr != 0)
        {
            storage[is].assign(dm_values[is], dm_values[is] + nnr);
        }
        data[is] = storage[is].data();
    }
    return data;
}

void Gint_rho::cal_gint()
{
    if (gint_info_->get_exec_precision() == GintPrecision::fp32)
    {
        std::vector<std::vector<float>> storage;
        const std::vector<const float *> data = float_dm_values(dm_layout_, dm_values_, storage);
        cal_rho_(data);
    }
    else
    {
        cal_rho_(dm_values_);
    }
}

template <typename Real>
void Gint_rho::cal_rho_(const std::vector<const Real *> &dm_values) const
{
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<Real> phi;
        // phi_dm is always double: phi_mul_dm writes the cast-to-double result
        // into it, and phi_dot_phi reads it as fp64 (so the rho reduction's
        // right-hand side is uniformly fp64 even on the fp32 path).
        std::vector<double> phi_dm;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrids_num(); i++)
        {
            const std::shared_ptr<BigGrid>& biggrid = gint_info_->get_biggrids()[i];
            if (biggrid->get_atoms().empty())
            {
                continue;
            }
            phi_op.set_bgrid(biggrid);
            const int phi_len = phi_op.get_rows() * phi_op.get_cols();
            phi.resize(phi_len);
            phi_dm.resize(phi_len);
            phi_op.set_phi(phi.data());
            for (std::size_t is = 0; is < dm_values.size(); ++is)
            {
                phi_op.phi_mul_dm(phi.data(), dm_layout_, dm_values[is], is_dm_symm_, phi_dm.data());
                phi_op.phi_dot_phi(phi.data(), phi_dm.data(), rho_[is]);
            }
        }
    }
}

void cal_gint_rho_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &dm_values, double **rho, bool is_dm_symm)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho_local");
#ifdef __CUDA
    if (info.use_gpu())
    {
        Gint_rho_gpu gint_rho(info, dm_layout, dm_values, rho, is_dm_symm);
        gint_rho.cal_gint();
    }
    else
#endif
    {
        Gint_rho gint_rho(info, dm_layout, dm_values, rho, is_dm_symm);
        gint_rho.cal_gint();
    }
    ModuleBase::timer::end("Gint", "cal_gint_rho_local");
}

void cal_gint_rho(const GintInfo &info, const std::vector<HContainer<double> *> &dm_vec,
                  const int nspin, double **rho, bool is_dm_symm)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho");
    const std::vector<HContainer<double>> dm_gint = prepare_grid_dm(info, dm_vec, nspin);
    const std::vector<const double *> dm_values = grid_dm_values(dm_gint);
    cal_gint_rho_local(info, dm_gint.front(), dm_values, rho, is_dm_symm);
    ModuleBase::timer::end("Gint", "cal_gint_rho");
}
} // namespace ModuleGint
