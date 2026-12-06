#include "gint_dvlocal.h"
#include "phi_operator.h"
#include "gint_interface.h"
#include <algorithm>

namespace ModuleGint
{

static void project_dvlocal(const GintInfo &info, const double *vr_eff, const HContainer<double> &hr_layout,
                            const std::array<double *, 3> &dhr_values, bool full_triangle)
{
    const double dr3 = info.get_mgrid_volume();
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> phi;
        std::vector<double> phi_vldr3;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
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
            phi.resize(phi_len);
            phi_vldr3.resize(phi_len);
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            phi_op.set_phi_dphi(phi.data(), dphi_x.data(), dphi_y.data(), dphi_z.data());
            phi_op.phi_mul_vldr3(vr_eff, dr3, phi.data(), phi_vldr3.data());
            const PhiOperator::TriPart tri = full_triangle ? PhiOperator::TriPart::Full : PhiOperator::TriPart::Upper;
            phi_op.phi_mul_phi(phi_vldr3.data(), dphi_x.data(), hr_layout, dhr_values[0], tri);
            phi_op.phi_mul_phi(phi_vldr3.data(), dphi_y.data(), hr_layout, dhr_values[1], tri);
            phi_op.phi_mul_phi(phi_vldr3.data(), dphi_z.data(), hr_layout, dhr_values[2], tri);
        }
    }
}

void Gint_dvlocal::cal_dvlocal()
{
    ModuleBase::TITLE("Gint", "cal_gint_dvlocal");
    ModuleBase::timer::start("Gint", "cal_gint_dvlocal");
    init_hr_gint_();
    const std::array<double *, 3> dhr_values{pvdpRx.get_wrapper(), pvdpRy.get_wrapper(), pvdpRz.get_wrapper()};
    project_dvlocal(*gint_info_, vr_eff_, pvdpRx, dhr_values, full_triangle_);
    ModuleBase::timer::end("Gint", "cal_gint_dvlocal");
}

void Gint_dvlocal::init_hr_gint_()
{
    pvdpRx = gint_info_->get_hr<double>();
    pvdpRy = gint_info_->get_hr<double>();
    pvdpRz = gint_info_->get_hr<double>();
}

void cal_gint_dvlocal_local(const GintInfo &info, const double *vr_eff, const HContainer<double> &hr_layout,
                            const std::array<double *, 3> &dhr_values, bool full_triangle)
{
    if (hr_layout.get_nnr() == 0)
    {
        return;
    }
    for (double *axis : dhr_values)
    {
        std::fill_n(axis, hr_layout.get_nnr(), 0.0);
    }
    project_dvlocal(info, vr_eff, hr_layout, dhr_values, full_triangle);
}

} // namespace ModuleGint
