#include "gint_tau.h"
#include "phi_operator.h"

namespace ModuleGint
{

void cal_tau_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint, double **kin)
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
        for (int i = 0; i < info.get_bgrids_num(); i++)
        {
            const std::shared_ptr<BigGrid>& biggrid = info.get_biggrids()[i];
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
            for (size_t is = 0; is < dm_gint.size(); is++)
            {
                phi_op.phi_mul_dm(dphi_x.data(), dm_gint[is], true, dphi_x_dm.data());
                phi_op.phi_mul_dm(dphi_y.data(), dm_gint[is], true, dphi_y_dm.data());
                phi_op.phi_mul_dm(dphi_z.data(), dm_gint[is], true, dphi_z_dm.data());
                phi_op.phi_dot_phi(dphi_x.data(), dphi_x_dm.data(), kin[is]);
                phi_op.phi_dot_phi(dphi_y.data(), dphi_y_dm.data(), kin[is]);
                phi_op.phi_dot_phi(dphi_z.data(), dphi_z_dm.data(), kin[is]);
            }
        }
    }
}

} // namespace ModuleGint
