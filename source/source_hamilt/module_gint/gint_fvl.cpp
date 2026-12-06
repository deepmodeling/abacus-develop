#include "gint_fvl.h"
#include "gint_rho.h"
#include "gint_interface.h"
#ifdef __CUDA
#include "gint_fvl_gpu.h"
#include "kernel/gint_gpu_vars.h"
#endif
#include "phi_operator.h"
#include "source_base/global_function.h"

namespace ModuleGint
{

void cal_gint_fvl(
    const GintInfo &info,
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl)
{
    ModuleBase::timer::start("Gint", "cal_gint_fvl");
    const std::vector<HContainer<double>> dm_gint = prepare_grid_dm(info, dm_vec, nspin);
    std::vector<const double *> dm_values;
    for (const HContainer<double> &dm_spin : dm_gint)
    {
        dm_values.push_back(dm_spin.get_wrapper());
    }
    cal_gint_fvl_local(info, dm_gint.front(), vr_eff, dm_values, isforce, isstress, fvl, svl);
    ModuleBase::timer::end("Gint", "cal_gint_fvl");
}

void cal_gint_fvl_local(const GintInfo &info, const HContainer<double> &dm_layout,
                        const std::vector<const double *> &vr_eff, const std::vector<const double *> &dm_values,
                        bool isforce, bool isstress, ModuleBase::matrix *fvl, ModuleBase::matrix *svl)
{
    if (dm_layout.get_nnr() == 0)
    {
        return;
    }
#ifdef __CUDA
    if (info.use_gpu())
    {
        const int device = info.get_dev_id();
        const GintDeviceGuard guard(device);
        Gint_fvl_gpu gint_fvl_gpu(info, dm_layout, vr_eff, dm_values, isforce, isstress, fvl, svl);
        gint_fvl_gpu.cal_gint();
    }
    else
#endif
    {
        Gint_fvl gint_fvl(info, dm_layout, vr_eff, dm_values, isforce, isstress, fvl, svl);
        gint_fvl.cal_gint();
    }
}

void Gint_fvl::cal_gint()
{
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> phi;
        std::vector<double> phi_vldr3;
        std::vector<double> phi_vldr3_dm;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
        ModuleBase::matrix *fvl_thread = nullptr;
        ModuleBase::matrix *svl_thread = nullptr;
        if (isforce_)
        {
            fvl_thread = new ModuleBase::matrix(*fvl_);
            fvl_thread->zero_out();
        }
        if (isstress_)
        {
            svl_thread = new ModuleBase::matrix(*svl_);
            svl_thread->zero_out();
        }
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
            phi.resize(phi_len);
            phi_vldr3.resize(phi_len);
            phi_vldr3_dm.resize(phi_len);
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            phi_op.set_phi_dphi(phi.data(), dphi_x.data(), dphi_y.data(), dphi_z.data());
            for (std::size_t is = 0; is < dm_values_.size(); is++)
            {
                phi_op.phi_mul_vldr3(vr_eff_[is], dr3_, phi.data(), phi_vldr3.data());
                phi_op.phi_mul_dm(phi_vldr3.data(), dm_layout_, dm_values_[is], false, phi_vldr3_dm.data());
                if (isforce_)
                {
                    phi_op.phi_dot_dphi(phi_vldr3_dm.data(), dphi_x.data(), dphi_y.data(), dphi_z.data(), fvl_thread);
                }
                if (isstress_)
                {
                    phi_op.phi_dot_dphi_r(phi_vldr3_dm.data(), dphi_x.data(), dphi_y.data(), dphi_z.data(), svl_thread);
                }
            }
        }
#pragma omp critical
        {
            if (isforce_)
            {
                fvl_[0] += fvl_thread[0];
                delete fvl_thread;
            }
            if (isstress_)
            {
                svl_[0] += svl_thread[0];
                delete svl_thread;
            }
        }
    }
}

} // namespace ModuleGint
