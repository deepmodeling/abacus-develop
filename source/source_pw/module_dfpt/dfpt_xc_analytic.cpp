#ifdef __LIBXC

#include "dfpt_xc_analytic.h"

#include "source_base/constants.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_hamilt/module_xc/libxc_host.h"

#include <cmath>
#include <complex>
#include <cstddef>

namespace ModuleDFPT
{
namespace
{
const int lda_type = 1;
const int gga_type = 2;

bool configure_xc(xc_func_type &func, int func_type, const std::vector<double> &ext_params)
{
    const xc_func_info_type *info = xc_func_get_info(&func);
    const int family = xc_func_info_get_family(info);
    const int flags = xc_func_info_get_flags(info);
    if (!(flags & XC_FLAGS_HAVE_FXC))
    {
        return false;
    }
    // Mixed GGA functionals can contain local terms, e.g. LDA correlation.
    const bool use_gga = func_type == gga_type && family == XC_FAMILY_GGA && (flags & XC_FLAGS_HAVE_VXC);
    if (family != XC_FAMILY_LDA && !use_gga)
    {
        return false;
    }
    if (!ext_params.empty())
    {
        const int nparams = xc_func_info_get_n_ext_params(info);
        if (ext_params.size() != static_cast<std::size_t>(nparams))
        {
            return false;
        }
        for (double param : ext_params)
        {
            if (!std::isfinite(param))
            {
                return false;
            }
        }
        const double *params = ext_params.data();
        xc_func_set_ext_params(&func, params);
    }
    return true;
}

void init_gradient(
    const ModulePW::PW_Basis &ground_basis,
    const std::vector<double> &rho0_r,
    std::vector<std::vector<double>> &grho_r,
    std::vector<double> &sigma)
{
    const int nrxx = ground_basis.nrxx;
    const int npw = ground_basis.npw;
    std::vector<std::complex<double>> rho0_g(npw);
    const double *rho_real = rho0_r.data();
    std::complex<double> *rho_recip = rho0_g.data();
    ground_basis.real2recip(rho_real, rho_recip);
    std::vector<std::complex<double>> grad_g(npw);
    std::vector<std::complex<double>> grad_r(nrxx);
    const int ncart = 3;
    grho_r.resize(ncart);
    sigma.resize(nrxx);
    for (int axis = 0; axis < ncart; ++axis)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            const double g_axis = ground_basis.tpiba * ground_basis.gcar[ig][axis]; // bohr^-1
            grad_g[ig] = std::complex<double>(0.0, g_axis) * rho0_g[ig];
        }
        const std::complex<double> *grad_recip = grad_g.data();
        std::complex<double> *grad_real = grad_r.data();
        ground_basis.recip2real(grad_recip, grad_real);
        grho_r[axis].resize(nrxx);
        for (int ir = 0; ir < nrxx; ++ir)
        {
            const double grad = grad_r[ir].real();
            grho_r[axis][ir] = grad;
            sigma[ir] += grad * grad;
        }
    }
}

void add_component(
    const xc_func_type &func,
    double weight,
    const std::vector<double> &rho0_r,
    const std::vector<double> &sigma,
    XC_First_Order &kernel)
{
    const xc_func_info_type *info = xc_func_get_info(&func);
    const bool lda = xc_func_info_get_family(info) == XC_FAMILY_LDA;
    const double scale_ry = ModuleBase::e2 * weight; // Libxc Hartree to Ry
    const std::size_t one_point = 1;
    const double rho_min = 1.0e-6;
    const double sigma_min = 1.0e-10;
    for (std::size_t ir = 0; ir < rho0_r.size(); ++ir)
    {
        const double rho = rho0_r[ir];
        double v2rho2 = 0.0;
        if (lda)
        {
            xc_lda_fxc(&func, one_point, &rho, &v2rho2);
            kernel.k_rr[ir] += scale_ry * v2rho2;
            continue;
        }
        if (std::abs(rho) <= rho_min)
        {
            continue;
        }
        double vrho = 0.0;
        double vsigma = 0.0;
        double v2rhosigma = 0.0;
        double v2sigma2 = 0.0;
        xc_gga_vxc_fxc(&func, one_point, &rho, &sigma[ir], &vrho, &vsigma, &v2rho2, &v2rhosigma, &v2sigma2);
        kernel.k_rr[ir] += scale_ry * v2rho2;
        if (sigma[ir] <= sigma_min)
        {
            continue; // Only the local derivative survives at zero gradient.
        }
        // sigma = |grad rho|^2 gives a factor of two per gradient derivative.
        kernel.k_sr[ir] += scale_ry * (2.0 * v2rhosigma);
        kernel.k_ss[ir] += scale_ry * (4.0 * v2sigma2);
        kernel.k_s[ir] += scale_ry * (2.0 * vsigma);
    }
}
} // namespace

std::unique_ptr<XC_First_Order> make_xc_kernel(
    const std::vector<int> &func_id,
    int func_type,
    const std::vector<double> &rho0_r,
    const ModulePW::PW_Basis &ground_basis,
    const std::vector<std::vector<double>> &ext_params,
    const std::vector<double> &weights)
{
    if (func_type != lda_type && func_type != gga_type)
    {
        return nullptr;
    }
    const int nrxx = ground_basis.nrxx;
    if (func_id.empty() || nrxx < 0 || rho0_r.size() != static_cast<std::size_t>(nrxx))
    {
        return nullptr;
    }
    if (ground_basis.nx <= 0 || ground_basis.ny <= 0 || ground_basis.nz <= 0)
    {
        return nullptr;
    }
    if (func_type == gga_type)
    {
        const bool missing_g = ground_basis.npw > 0 && ground_basis.gcar == nullptr;
        if (ground_basis.npw < 0 || missing_g)
        {
            return nullptr;
        }
    }
    const std::size_t nfunc = func_id.size();
    const bool defaults = ext_params.empty() && weights.empty();
    if (!defaults && (ext_params.size() != nfunc || weights.size() != nfunc))
    {
        return nullptr;
    }

    // Validate all components before any FFT or kernel evaluation.
    const std::vector<double> no_params;
    std::vector<xc_func_type> components(nfunc);
    std::size_t ic = 0;
    for (; ic < nfunc; ++ic)
    {
        if (!defaults && !std::isfinite(weights[ic]))
        {
            break;
        }
        const int status = XC_Functional_Libxc::init_func_host(&components[ic], func_id[ic], XC_UNPOLARIZED);
        if (status != 0)
        {
            break;
        }
        const std::vector<double> &params = defaults ? no_params : ext_params[ic];
        if (!configure_xc(components[ic], func_type, params))
        {
            xc_func_end(&components[ic]);
            break;
        }
    }
    if (ic != nfunc)
    {
        for (std::size_t j = 0; j < ic; ++j)
        {
            xc_func_end(&components[j]);
        }
        return nullptr;
    }

    std::unique_ptr<XC_First_Order> kernel(new XC_First_Order);
    kernel->func_type = func_type;
    kernel->ground_basis = &ground_basis;
    kernel->k_rr.resize(nrxx);
    std::vector<double> sigma;
    if (func_type == gga_type)
    {
        init_gradient(ground_basis, rho0_r, kernel->grho_r, sigma);
        kernel->k_sr.resize(nrxx);
        kernel->k_ss.resize(nrxx);
        kernel->k_s.resize(nrxx);
    }
    for (std::size_t i = 0; i < components.size(); ++i)
    {
        const double weight = defaults ? 1.0 : weights[i];
        add_component(components[i], weight, rho0_r, sigma, *kernel);
        xc_func_end(&components[i]);
    }
    for (int ir = 0; ir < nrxx; ++ir)
    {
        if (!std::isfinite(kernel->k_rr[ir]))
        {
            return nullptr;
        }
        if (func_type == gga_type)
        {
            const bool finite_mix = std::isfinite(kernel->k_sr[ir]) && std::isfinite(kernel->k_ss[ir]);
            if (!finite_mix || !std::isfinite(kernel->k_s[ir]))
            {
                return nullptr;
            }
        }
    }
    return kernel;
}

} // namespace ModuleDFPT

#endif // __LIBXC
