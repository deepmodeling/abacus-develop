#include "gint_interface.h"
#include "gint_drho.h"
#include "gint_rho.h"
#include "gint_fvl_meta.h"
#include "gint_tau.h"
#include "gint_vl_metagga.h"
#include "gint_vl_mgga_n4.h"
#include "gint_vl_nspin4.h"
#include "source_base/timer.h"

#ifdef __CUDA
#include "gint_fvl_meta_gpu.h"
#include "gint_tau_gpu.h"
#include "gint_vl_metagga_gpu.h"
#include "gint_vl_mgga_n4_gpu.h"
#include "gint_vl_nspin4_gpu.h"
#endif

namespace ModuleGint
{

void cal_gint_vl(const double *vr_eff, HContainer<double> *hR)
{
    const GintInfo &info = Gint::get_gint_info();
    cal_gint_vl(info, vr_eff, hR);
}

// nspin == 4 case
void cal_gint_vl(std::vector<const double *> vr_eff, HContainer<std::complex<double>> *hR)
{
#ifdef __CUDA
    if (Gint::get_gint_info().use_gpu())
    {
        Gint_vl_nspin4_gpu gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    }
    else
#endif
    {
        Gint_vl_nspin4 gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    }
}

void cal_gint_vl_metagga(const double *vr_eff, const double *vfork, HContainer<double> *hR)
{
#ifdef __CUDA
    if (Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_gpu gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    }
    else
#endif
    {
        Gint_vl_metagga gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    }
}

// nspin == 4 case
void cal_gint_vl_metagga(
    std::vector<const double *> vr_eff, std::vector<const double *> vofk, HContainer<std::complex<double>> *hR)
{
#ifdef __CUDA
    if (Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_nspin4_gpu gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    }
    else
#endif
    {
        Gint_vl_metagga_nspin4 gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    }
}

void cal_gint_rho(
    const std::vector<HContainer<double> *> &dm_vec,
    const int nspin,
    double **rho,
    bool is_dm_symm)
{
    const GintInfo &info = Gint::get_gint_info();
    cal_gint_rho(info, dm_vec, nspin, rho, is_dm_symm);
}

void cal_gint_drho(
    const std::vector<HContainer<double> *> &dm_vec,
    const int nspin,
    double **drho_x,
    double **drho_y,
    double **drho_z)
{
    // CPU/fp64 only: set_phi_dphi provides double-precision gradients (no GPU/fp32 path).
    Gint_drho gint_drho(dm_vec, nspin, drho_x, drho_y, drho_z);
    gint_drho.cal_gint();
}

static void integrate_tau(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint,
                          double **tau, double **rho)
{
#ifdef __CUDA
    if (info.use_gpu())
    {
        // Tau always uses fp64. Only fp32 rho needs its own converted device buffer.
        if (rho && info.get_exec_precision() == GintPrecision::fp32)
        {
            cal_gint_rho_local(info, dm_gint, rho, true);
            rho = nullptr;
        }
        cal_tau_gpu_local(info, dm_gint, tau, rho);
        return;
    }
#endif
    if (rho)
    {
        cal_gint_rho_local(info, dm_gint, rho, true);
    }
    cal_tau_local(info, dm_gint, tau);
}

void cal_gint_rho_tau(const std::vector<HContainer<double> *> &dm_vec, int nspin, double **rho, double **tau)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho_tau");
    const GintInfo &info = Gint::get_gint_info();
    const std::vector<HContainer<double>> dm_gint = prepare_grid_dm(info, dm_vec, nspin);
    integrate_tau(info, dm_gint, tau, rho);
    ModuleBase::timer::end("Gint", "cal_gint_rho_tau");
}

void cal_gint_tau(const std::vector<HContainer<double> *> &dm_vec, const int nspin, double **tau)
{
    ModuleBase::timer::start("Gint", "cal_gint_tau");
    const GintInfo &info = Gint::get_gint_info();
    const std::vector<HContainer<double>> dm_gint = prepare_grid_dm(info, dm_vec, nspin);
    integrate_tau(info, dm_gint, tau, nullptr);
    ModuleBase::timer::end("Gint", "cal_gint_tau");
}

void cal_gint_fvl(
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl)
{
    const GintInfo &info = Gint::get_gint_info();
    cal_gint_fvl(info, nspin, vr_eff, dm_vec, isforce, isstress, fvl, svl);
}

void cal_gint_fvl_meta(
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<const double *> &vofk,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl)
{
#ifdef __CUDA
    if (Gint::get_gint_info().use_gpu())
    {
        Gint_fvl_meta_gpu gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    }
    else
#endif
    {
        Gint_fvl_meta gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    }
}

} // namespace ModuleGint
