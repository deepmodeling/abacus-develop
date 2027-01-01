// Pointwise LibXC GGA / hybrid-GGA evaluation adapters for nspin = 1 and nspin = 2/4.

#ifdef __LIBXC

#include "libxc_abacus.h"

#include <array>
#include <cmath>
#include <vector>
#include <xc.h>

namespace
{

bool is_unpolarized_gga_negligible(const double rho, const double grho)
{
    constexpr double rho_threshold = 1.0e-6;
    constexpr double grho_threshold = 1.0e-10;
    return rho <= rho_threshold || grho < grho_threshold;
}

} // namespace

void XC_Functional_Libxc::gcxc_libxc(
    const std::vector<xc_func_type> &funcs,
    const double &rho,
    const double &grho,
    double &sxc,
    double &v1xc,
    double &v2xc)
{
    sxc = 0.0;
    v1xc = 0.0;
    v2xc = 0.0;

    if (is_unpolarized_gga_negligible(rho, grho))
    {
        return;
    }

    for (const xc_func_type &func : funcs)
    {
        double exc_per_particle = 0.0;
        double vrho = 0.0;
        double vsigma = 0.0;
        xc_gga_exc_vxc(&func, 1, &rho, &grho, &exc_per_particle, &vrho, &vsigma);
        sxc += exc_per_particle * rho;
        v1xc += vrho;
        v2xc += 2.0 * vsigma;
    }
}

void XC_Functional_Libxc::gcxc_libxc(
    const std::vector<int> &func_id,
    const double &rho,
    const double &grho,
    double &sxc,
    double &v1xc,
    double &v2xc,
    const double hybrid_alpha,
    const double hse_omega)
{
    if (is_unpolarized_gga_negligible(rho, grho))
    {
        sxc = 0.0;
        v1xc = 0.0;
        v2xc = 0.0;
        return;
    }

    std::vector<xc_func_type> funcs
        = XC_Functional_Libxc::init_func(func_id, XC_UNPOLARIZED, hybrid_alpha, hse_omega);

    gcxc_libxc(funcs, rho, grho, sxc, v1xc, v2xc);

    XC_Functional_Libxc::finish_func(funcs);
}

void XC_Functional_Libxc::gcxc_spin_libxc(
    const std::vector<xc_func_type> &funcs,
    const double rhoup,
    const double rhodw,
    const ModuleBase::Vector3<double> gdr1,
    const ModuleBase::Vector3<double> gdr2,
    double &sxc,
    double &v1xcup,
    double &v1xcdw,
    double &v2xcup,
    double &v2xcdw,
    double &v2xcud)
{
    sxc = 0.0;
    v1xcup = 0.0;
    v1xcdw = 0.0;
    v2xcup = 0.0;
    v2xcdw = 0.0;
    v2xcud = 0.0;

    const std::array<double, 2> rho_spin = {rhoup, rhodw};
    const std::array<double, 3> sigma_spin = {gdr1.norm2(), gdr1 * gdr2, gdr2.norm2()};

    constexpr double rho_threshold = 1.0e-6;
    constexpr double grad_threshold = 1.0e-10;

    for (const xc_func_type &func : funcs)
    {
        const int family = func.info->family;
        if (family != XC_FAMILY_GGA && family != XC_FAMILY_HYB_GGA)
        {
            continue;
        }

        std::array<double, 2> channel_mask = {1.0, 1.0};
        if (func.info->kind == XC_CORRELATION)
        {
            const double abs_sigma_up = std::abs(sigma_spin[0]);
            const double grad_up = std::sqrt(abs_sigma_up);
            if (rho_spin[0] < rho_threshold || grad_up < grad_threshold)
            {
                channel_mask[0] = 0.0;
            }

            const double abs_sigma_dw = std::abs(sigma_spin[2]);
            const double grad_dw = std::sqrt(abs_sigma_dw);
            if (rho_spin[1] < rho_threshold || grad_dw < grad_threshold)
            {
                channel_mask[1] = 0.0;
            }
        }

        double exc_per_particle = 0.0;
        std::array<double, 2> vrho = {0.0, 0.0};
        std::array<double, 3> vsigma = {0.0, 0.0, 0.0};
        xc_gga_exc_vxc(&func, 1, rho_spin.data(), sigma_spin.data(), &exc_per_particle, vrho.data(), vsigma.data());

        const double effective_rho = rho_spin[0] * channel_mask[0] + rho_spin[1] * channel_mask[1];
        sxc += exc_per_particle * effective_rho;
        v1xcup += vrho[0] * channel_mask[0];
        v1xcdw += vrho[1] * channel_mask[1];
        v2xcup += 2.0 * vsigma[0] * channel_mask[0];
        v2xcud += vsigma[1] * channel_mask[0] * channel_mask[1];
        v2xcdw += 2.0 * vsigma[2] * channel_mask[1];
    }
}

void XC_Functional_Libxc::gcxc_spin_libxc(
    const std::vector<int> &func_id,
    const double rhoup,
    const double rhodw,
    const ModuleBase::Vector3<double> gdr1,
    const ModuleBase::Vector3<double> gdr2,
    double &sxc,
    double &v1xcup,
    double &v1xcdw,
    double &v2xcup,
    double &v2xcdw,
    double &v2xcud,
    const double hybrid_alpha,
    const double hse_omega)
{
    std::vector<xc_func_type> funcs
        = XC_Functional_Libxc::init_func(func_id, XC_POLARIZED, hybrid_alpha, hse_omega);

    gcxc_spin_libxc(funcs, rhoup, rhodw, gdr1, gdr2, sxc, v1xcup, v1xcdw, v2xcup, v2xcdw, v2xcud);

    XC_Functional_Libxc::finish_func(funcs);
}

#endif
