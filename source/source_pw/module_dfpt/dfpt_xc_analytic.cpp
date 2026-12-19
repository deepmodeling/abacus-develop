#ifdef __LIBXC

#include "dfpt_xc_analytic.h"

#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include "source_hamilt/module_xc/libxc_host.h"

#include <cmath>
#include <complex>
#include <vector>

namespace ModuleDFPT
{

namespace
{
// QE dgradcorr thresholds: no gradient-kernel response where the
// ground-state density or its gradient is negligible
const double epsr = 1.0e-6;
const double epsg = 1.0e-10;

// libxc works in Hartree; the DFPT potentials are in Ry (e2 = 2)
const double ha_to_ry = 2.0;
} // namespace

XC_First_Order_Analytic::XC_First_Order_Analytic(
    const std::vector<int> &func_id,
    const int func_type,
    const std::vector<double> &rho0_r,
    ModulePW::PW_Basis *ground_basis)
    : func_type_(func_type), func_id_(func_id), ground_basis_(ground_basis)
{
    ModuleBase::TITLE("XC_First_Order_Analytic", "XC_First_Order_Analytic");
    if (func_type != 1 && func_type != 2)
    {
        ModuleBase::WARNING_QUIT("XC_First_Order_Analytic", "only LDA (1) and GGA (2) kernels are supported");
    }
    if (func_id_.empty() || ground_basis_ == nullptr || static_cast<int>(rho0_r.size()) != ground_basis_->nrxx)
    {
        ModuleBase::WARNING_QUIT("XC_First_Order_Analytic", "invalid func_id / basis / rho0 size");
    }
    this->init_gradient_(rho0_r);
    this->init_kernel_fields_(rho0_r);
}

XC_First_Order_Analytic::XC_First_Order_Analytic(
    const std::vector<int> &func_id,
    const int func_type,
    const std::vector<double> &rho0_r,
    ModulePW::PW_Basis *ground_basis,
    const std::vector<std::vector<double>> &ext_params_per_func,
    const std::vector<double> &weights)
    : XC_First_Order_Analytic(func_id, func_type, rho0_r, ground_basis)
{
    // delegating ctor already built the default kernel fields; the
    // configured factors require rebuilding them with the parameters
    // applied, so validate first and reconstruct
    if (ext_params_per_func.size() != func_id.size() || weights.size() != func_id.size())
    {
        ModuleBase::WARNING_QUIT(
            "XC_First_Order_Analytic", "ext_params_per_func / weights must match func_id elementwise");
    }
    ext_params_ = ext_params_per_func;
    weights_ = weights;
    this->init_kernel_fields_(rho0_r);
}

void XC_First_Order_Analytic::set_context(const ModuleBase::Vector3<double> &q_cart) const
{
    q_cart_ = q_cart;
    q_set_ = true;
}

void XC_First_Order_Analytic::init_gradient_(const std::vector<double> &rho0_r)
{
    const int nrxx = ground_basis_->nrxx;
    const int npw = ground_basis_->npw;
    std::vector<std::complex<double>> rho0_g(npw);
    ground_basis_->real2recip(rho0_r.data(), rho0_g.data());
    grho_.assign(3, std::vector<double>(nrxx, 0.0));
    std::vector<std::complex<double>> g_g(npw);
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            // pw gcar is dimensionless (2 pi not folded in): the physical
            // wavevector is tpiba * gcar, in 1/lat0
            const double g = ground_basis_->tpiba * ground_basis_->gcar[ig][ipol];
            g_g[ig] = std::complex<double>(0.0, g) * rho0_g[ig];
        }
        std::vector<std::complex<double>> g_r(nrxx);
        ground_basis_->recip2real(g_g.data(), g_r.data());
        for (int ir = 0; ir < nrxx; ++ir)
        {
            grho_[ipol][ir] = g_r[ir].real();
        }
    }
}

void XC_First_Order_Analytic::init_kernel_fields_(const std::vector<double> &rho0_r)
{
    const int nrxx = ground_basis_->nrxx;
    k_rr_.assign(nrxx, 0.0);
    k_sr_.assign(nrxx, 0.0);
    k_ss_.assign(nrxx, 0.0);
    k_s_.assign(nrxx, 0.0);

    // sigma = |grad rho0|^2 for the GGA branch
    std::vector<double> sigma(nrxx, 0.0);
    if (func_type_ == 2)
    {
        for (int ir = 0; ir < nrxx; ++ir)
        {
            for (int ipol = 0; ipol < 3; ++ipol)
            {
                sigma[ir] += grho_[ipol][ir] * grho_[ipol][ir];
            }
        }
    }

    // open every functional component once, accumulate the fields, close
    for (size_t ifunc = 0; ifunc < func_id_.size(); ++ifunc)
    {
        xc_func_type func;
        if (XC_Functional_Libxc::init_func_host(&func, func_id_[ifunc], XC_UNPOLARIZED) != 0)
        {
            ModuleBase::WARNING_QUIT("XC_First_Order_Analytic", "xc_func_init failed");
        }
        // apply the ground-state effective parameters (external override
        // in-built; empty = libxc defaults) so the kernel differentiates
        // the SAME functional the GS run used
        if (ifunc < ext_params_.size() && !ext_params_[ifunc].empty())
        {
            const xc_func_info_type *info = xc_func_get_info(&func);
            const int nref = xc_func_info_get_n_ext_params(info);
            if (static_cast<int>(ext_params_[ifunc].size()) != nref)
            {
                ModuleBase::WARNING_QUIT(
                    "XC_First_Order_Analytic",
                    "invalid number of external parameters for libxc functional id " + std::to_string(func_id_[ifunc]));
            }
            xc_func_set_ext_params(&func, ext_params_[ifunc].data());
        }
        // signed per-component combination factor (e.g. BLYP_LR subtracts
        // its short-range components)
        const double w = ifunc < weights_.size() ? weights_[ifunc] : 1.0;
        // dispatch per COMPONENT family: a functional combination may mix
        // LDA and GGA members (func_type_ only reflects the overall type),
        // and the LDA entry points must be used for LDA-family components
        const int family = xc_func_info_get_family(xc_func_get_info(&func));
        if (family == XC_FAMILY_LDA)
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                double v2rho2 = 0.0;
                const double rho = rho0_r[ir];
                xc_lda_fxc(&func, 1, &rho, &v2rho2);
                // libxc vrho is already the potential d(rho e)/d rho, so
                // the kernel is its plain derivative (QE dmuxc convention)
                k_rr_[ir] += ha_to_ry * w * v2rho2;
            }
        }
        else
        {
            for (int ir = 0; ir < nrxx; ++ir)
            {
                const double rho = rho0_r[ir];
                const double sig = sigma[ir];
                if (std::abs(rho) <= epsr)
                {
                    continue; // no XC response where the density vanishes
                }
                double zk = 0.0;
                double vrho = 0.0;
                double vsigma = 0.0;
                xc_gga_exc_vxc(&func, 1, &rho, &sig, &zk, &vrho, &vsigma);
                double v2rho2 = 0.0;
                double v2rhosigma = 0.0;
                double v2sigma2 = 0.0;
                xc_gga_fxc(&func, 1, &rho, &sig, &v2rho2, &v2rhosigma, &v2sigma2);
                // the local (rho-rho) response is finite in the zero-gradient
                // limit (the LDA-like term of the GGA functional), so only
                // the density guard applies; QE retains it through the
                // separately accumulated local term of dv_of_drho
                k_rr_[ir] += ha_to_ry * w * v2rho2;
                if (sig <= epsg)
                {
                    continue; // gradient kernel vanishes in the flat limit
                }
                // sigma = |grad rho0|^2 chain factors of the dgradcorr
                // algebra: s1 = grho.gdrho = d sigma / 2, so the response
                // e_rho_sigma d(sigma) carries the factor 2 and the
                // e_sigma_sigma term the factor 4 (QE xc_wrapper_d_gga
                // convention; no rho renormalization, the potential-form
                // kernel cancels it)
                k_sr_[ir] += ha_to_ry * w * (2.0 * v2rhosigma);
                k_ss_[ir] += ha_to_ry * w * (4.0 * v2sigma2);
                k_s_[ir] += ha_to_ry * w * (2.0 * vsigma);
            }
        }
        xc_func_end(&func);
    }
}

void XC_First_Order_Analytic::compute_dvxc(
    const ModulePW::PW_Basis &response_basis, const std::vector<std::complex<double>> &drho_r,
    std::vector<std::complex<double>> &dvxc_r) const
{
    // At finite q the response basis can span the complete FFT box
    // while ground_basis_ still represents the original density sphere.
    // They share the grid indexing the cached kernel fields.
    if (response_basis.nx != ground_basis_->nx || response_basis.ny != ground_basis_->ny ||
        response_basis.nz != ground_basis_->nz || response_basis.nrxx != ground_basis_->nrxx)
    {
        ModuleBase::WARNING_QUIT("XC_First_Order_Analytic", "response basis must share the GS real-space grid");
    }
    const int nrxx = response_basis.nrxx;
    const int npw = response_basis.npw;
    if (static_cast<int>(drho_r.size()) != nrxx)
    {
        ModuleBase::WARNING_QUIT("XC_First_Order_Analytic", "drho_r is not on the rho grid");
    }
    dvxc_r.assign(nrxx, std::complex<double>(0.0, 0.0));
    if (func_type_ == 1)
    {
        // LDA: dvxc = f_rho A, no q dependence
        for (int ir = 0; ir < nrxx; ++ir)
        {
            dvxc_r[ir] = k_rr_[ir] * drho_r[ir];
        }
        return;
    }

    // GGA: dgradcorr with the total-field gradient i (G + q)
    const double qx = q_set_ ? q_cart_.x : 0.0;
    const double qy = q_set_ ? q_cart_.y : 0.0;
    const double qz = q_set_ ? q_cart_.z : 0.0;
    std::vector<std::complex<double>> a_g(npw);
    response_basis.real2recip(drho_r.data(), a_g.data());

    // gdrho(ipol, r) = F^-1[ i tpiba (G + q)_ipol A(G) ]: physical
    // gradient of the carrier-carrying field, 1/lat0 units
    std::vector<std::vector<std::complex<double>>> gdrho(
        3, std::vector<std::complex<double>>(nrxx, std::complex<double>(0.0, 0.0)));
    std::vector<std::complex<double>> g_g(npw);
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        const double q_ipol = ipol == 0 ? qx : (ipol == 1 ? qy : qz);
        for (int ig = 0; ig < npw; ++ig)
        {
            const double w = response_basis.tpiba * (response_basis.gcar[ig][ipol] + q_ipol);
            g_g[ig] = std::complex<double>(0.0, w) * a_g[ig];
        }
        response_basis.recip2real(g_g.data(), gdrho[ipol].data());
    }

    // s1 = grad rho0 . gdrho
    std::vector<std::complex<double>> s1(nrxx, std::complex<double>(0.0, 0.0));
    for (int ir = 0; ir < nrxx; ++ir)
    {
        for (int ipol = 0; ipol < 3; ++ipol)
        {
            s1[ir] += grho_[ipol][ir] * gdrho[ipol][ir];
        }
    }

    // local part and the h field whose q-gradient completes the response
    std::vector<std::vector<std::complex<double>>> h(
        3, std::vector<std::complex<double>>(nrxx, std::complex<double>(0.0, 0.0)));
    for (int ir = 0; ir < nrxx; ++ir)
    {
        dvxc_r[ir] = k_rr_[ir] * drho_r[ir] + k_sr_[ir] * s1[ir];
        const std::complex<double> fac = k_sr_[ir] * drho_r[ir] + k_ss_[ir] * s1[ir];
        for (int ipol = 0; ipol < 3; ++ipol)
        {
            h[ipol][ir] = fac * grho_[ipol][ir] + k_s_[ir] * gdrho[ipol][ir];
        }
    }

    // dvxc -= F^-1[ i tpiba (G + q) . h(G) ]
    std::vector<std::complex<double>> dh_g(npw, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> h_g(npw);
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        const double q_ipol = ipol == 0 ? qx : (ipol == 1 ? qy : qz);
        response_basis.real2recip(h[ipol].data(), h_g.data());
        for (int ig = 0; ig < npw; ++ig)
        {
            const double w = response_basis.tpiba * (response_basis.gcar[ig][ipol] + q_ipol);
            dh_g[ig] += std::complex<double>(0.0, w) * h_g[ig];
        }
    }
    std::vector<std::complex<double>> dh_r(nrxx);
    response_basis.recip2real(dh_g.data(), dh_r.data());
    for (int ir = 0; ir < nrxx; ++ir)
    {
        dvxc_r[ir] -= dh_r[ir];
    }
}

} // namespace ModuleDFPT

#endif // __LIBXC
