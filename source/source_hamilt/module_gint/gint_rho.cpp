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

template <typename Real>
static void contract_rho(const GintInfo &info, const HContainer<double> &dm_layout,
                         const std::vector<const Real *> &dm_values, double **rho, bool is_dm_symm)
{
#ifdef __CUDA
    if (info.use_gpu())
    {
        cal_rho_gpu(info, dm_layout, dm_values, rho, is_dm_symm);
        return;
    }
#endif
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<Real> phi;
        // phi_dm is always double: phi_mul_dm writes the cast-to-double result
        // into it, and phi_dot_phi reads it as fp64 (so the rho reduction's
        // right-hand side is uniformly fp64 even on the fp32 path).
        std::vector<double> phi_dm;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrids_num(); i++)
        {
            const std::shared_ptr<BigGrid>& biggrid = info.get_biggrids()[i];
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
                phi_op.phi_mul_dm(phi.data(), dm_layout, dm_values[is], is_dm_symm, phi_dm.data());
                phi_op.phi_dot_phi(phi.data(), phi_dm.data(), rho[is]);
            }
        }
    }
}

void cal_gint_rho_local(const GintInfo &info, const HContainer<double> &dm_layout,
                        const std::vector<const double *> &dm_values, double **rho, bool is_dm_symm)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho_local");
    if (info.get_exec_precision() == GintPrecision::fp32)
    {
        const std::size_t nnr = dm_layout.get_nnr();
        std::vector<std::vector<float>> converted(dm_values.size());
        std::vector<const float *> data(dm_values.size());
        for (std::size_t is = 0; is < dm_values.size(); ++is)
        {
            if (nnr != 0)
            {
                converted[is].assign(dm_values[is], dm_values[is] + nnr);
            }
            data[is] = converted[is].data();
        }
        contract_rho(info, dm_layout, data, rho, is_dm_symm);
    }
    else
    {
        contract_rho(info, dm_layout, dm_values, rho, is_dm_symm);
    }
    ModuleBase::timer::end("Gint", "cal_gint_rho_local");
}

std::vector<HContainer<double>> prepare_grid_dm(const GintInfo &info,
                                                const std::vector<HContainer<double> *> &dm_2d, int nspin)
{
    std::vector<HContainer<double>> dm_gint(nspin);
    for (HContainer<double> &dm_spin : dm_gint)
    {
        dm_spin = info.get_hr<double>();
    }
    dm_2d_to_gint(info, dm_2d, dm_gint);
    return dm_gint;
}

void cal_gint_rho_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint,
                        double **rho, bool is_dm_symm)
{
    std::vector<const double *> dm_values;
    for (const HContainer<double> &dm_spin : dm_gint)
    {
        dm_values.push_back(dm_spin.get_wrapper());
    }
    cal_gint_rho_local(info, dm_gint.front(), dm_values, rho, is_dm_symm);
}

void cal_gint_rho(const GintInfo &info, const std::vector<HContainer<double> *> &dm_vec,
                  const int nspin, double **rho, bool is_dm_symm)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho");
    const std::vector<HContainer<double>> dm_gint = prepare_grid_dm(info, dm_vec, nspin);
    cal_gint_rho_local(info, dm_gint, rho, is_dm_symm);
    ModuleBase::timer::end("Gint", "cal_gint_rho");
}
} // namespace ModuleGint
