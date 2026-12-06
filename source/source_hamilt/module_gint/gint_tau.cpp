#include "gint_tau.h"
#include "gint_interface.h"
#include "source_base/timer.h"
#ifdef __CUDA
#include "gint_tau_gpu.h"
#endif
#include "phi_operator.h"

namespace ModuleGint
{

void Gint_tau::cal_gint()
{
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
        std::vector<double> dphi_x_dm;
        std::vector<double> dphi_y_dm;
        std::vector<double> dphi_z_dm;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrids_num(); i++)
        {
            const std::shared_ptr<BigGrid>& biggrid = gint_info_->get_biggrids()[i];
            if (biggrid->get_atoms().size() == 0)
            {
                continue;
            }
            phi_op.set_bgrid(biggrid);
            const int phi_len = phi_op.get_rows() * phi_op.get_cols();
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            dphi_x_dm.resize(phi_len);
            dphi_y_dm.resize(phi_len);
            dphi_z_dm.resize(phi_len);
            phi_op.set_phi_dphi(nullptr, dphi_x.data(), dphi_y.data(), dphi_z.data());
            for (size_t is = 0; is < dm_values_.size(); is++)
            {
                phi_op.phi_mul_dm(dphi_x.data(), dm_layout_, dm_values_[is], is_dm_symm_, dphi_x_dm.data());
                phi_op.phi_mul_dm(dphi_y.data(), dm_layout_, dm_values_[is], is_dm_symm_, dphi_y_dm.data());
                phi_op.phi_mul_dm(dphi_z.data(), dm_layout_, dm_values_[is], is_dm_symm_, dphi_z_dm.data());
                phi_op.phi_dot_phi(dphi_x.data(), dphi_x_dm.data(), kin_[is]);
                phi_op.phi_dot_phi(dphi_y.data(), dphi_y_dm.data(), kin_[is]);
                phi_op.phi_dot_phi(dphi_z.data(), dphi_z_dm.data(), kin_[is]);
            }
        }
    }
}

void cal_gint_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &dm_values, double **tau, bool is_dm_symm)
{
    ModuleBase::timer::start("Gint", "cal_gint_tau_local");
#ifdef __CUDA
    if (info.use_gpu())
    {
        Gint_tau_gpu gint_tau(info, dm_layout, dm_values, tau, is_dm_symm);
        gint_tau.cal_gint();
    }
    else
#endif
    {
        Gint_tau gint_tau(info, dm_layout, dm_values, tau, is_dm_symm);
        gint_tau.cal_gint();
    }
    ModuleBase::timer::end("Gint", "cal_gint_tau_local");
}

void cal_gint_rho_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                            const std::vector<const double *> &dm_values, double **rho, double **tau, bool is_dm_symm)
{
#ifdef __CUDA
    if (info.use_gpu() && info.get_exec_precision() == GintPrecision::fp64)
    {
        Gint_tau_gpu gint_tau(info, dm_layout, dm_values, tau, is_dm_symm);
        gint_tau.cal_gint(rho);
        return;
    }
#endif
    // Tau uses fp64 even when rho uses fp32. Both consume the same grid-local DM.
    cal_gint_rho_local(info, dm_layout, dm_values, rho, is_dm_symm);
    cal_gint_tau_local(info, dm_layout, dm_values, tau, is_dm_symm);
}

} // namespace ModuleGint
