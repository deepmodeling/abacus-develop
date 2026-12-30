// Pointwise dispatch wrappers for built-in GGA gradient-correction functionals:
//   - XC_Functional::gcxc     : spin-unpolarized exchange + correlation gradient correction
//   - XC_Functional::gcx_spin : spin-polarized exchange gradient correction
//   - XC_Functional::gcc_spin : spin-polarized correlation gradient correction

#ifdef __LIBXC
#include <xc_funcs.h>
#endif

#include "xc_functional.h"

#include "source_base/global_function.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace
{

bool try_eval_unpolarized_exchange(
    const int id,
    const double rho,
    const double grho,
    double &s,
    double &v1,
    double &v2)
{
    switch (id)
    {
    case XC_GGA_X_B88:
    {
        XC_Functional::becke88(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_X_PW91:
    {
        XC_Functional::ggax(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_X_PBE:
    {
        const int flag = 0;
        XC_Functional::pbex(rho, grho, flag, s, v1, v2);
        return true;
    }
    case XC_GGA_X_PBE_R:
    {
        const int flag = 1;
        XC_Functional::pbex(rho, grho, flag, s, v1, v2);
        return true;
    }
    case XC_GGA_X_PBE_SOL:
    {
        const int flag = 2;
        XC_Functional::pbex(rho, grho, flag, s, v1, v2);
        return true;
    }
    case XC_GGA_X_WC:
    {
        XC_Functional::wcx(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_X_OPTX:
    {
        XC_Functional::optx(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_X_HCTH_A:
    {
        XC_Functional::hcth(rho, grho, s, v1, v2);
        return true;
    }
    default:
    {
        return false;
    }
    }
}

bool try_eval_unpolarized_corr_or_hybrid(
    const int id,
    const double rho,
    const double grho,
    const double hybrid_alpha,
    double &s,
    double &v1,
    double &v2)
{
    switch (id)
    {
    case XC_GGA_C_HCTH_A:
    {
        // HCTH/120 combines exchange and correlation inside XC_GGA_X_HCTH_A.
        s = 0.0;
        v1 = 0.0;
        v2 = 0.0;
        return true;
    }
    case XC_GGA_C_P86:
    {
        XC_Functional::perdew86(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_C_PW91:
    {
        XC_Functional::ggac(rho, grho, s, v1, v2);
        return true;
    }
    case XC_GGA_C_PBE:
    {
        const int flag = 0;
        XC_Functional::pbec(rho, grho, flag, s, v1, v2);
        return true;
    }
    case XC_GGA_C_PBE_SOL:
    {
        const int flag = 1;
        XC_Functional::pbec(rho, grho, flag, s, v1, v2);
        return true;
    }
    case XC_GGA_C_LYP:
    {
        XC_Functional::glyp(rho, grho, s, v1, v2);
        return true;
    }
    case XC_HYB_GGA_XC_PBEH:
    {
        const int flag = 0;
        const double dft_exch_weight = 1.0 - hybrid_alpha;
        double sx = 0.0;
        double v1x = 0.0;
        double v2x = 0.0;
        double sc = 0.0;
        double v1c = 0.0;
        double v2c = 0.0;
        XC_Functional::pbex(rho, grho, flag, sx, v1x, v2x);
        XC_Functional::pbec(rho, grho, flag, sc, v1c, v2c);
        s = dft_exch_weight * sx + sc;
        v1 = dft_exch_weight * v1x + v1c;
        v2 = dft_exch_weight * v2x + v2c;
        return true;
    }
    default:
    {
        return false;
    }
    }
}

void eval_spin_exchange_channel(
    const int id,
    const double rho_s,
    const double grho_s2,
    const double hybrid_alpha,
    double &sx_s,
    double &v1x_s,
    double &v2x_s)
{
    constexpr double channel_threshold = 1.0e-10;
    const double abs_grho_s2 = std::abs(grho_s2);
    const double grad_norm_s = std::sqrt(abs_grho_s2);
    if (rho_s <= channel_threshold || grad_norm_s <= channel_threshold)
    {
        sx_s = 0.0;
        v1x_s = 0.0;
        v2x_s = 0.0;
        return;
    }

    const double rho_scaled = 2.0 * rho_s;
    const double grho_scaled = 4.0 * grho_s2;

    switch (id)
    {
    case XC_GGA_X_B88:
    {
        XC_Functional::becke88_spin(rho_s, grho_s2, sx_s, v1x_s, v2x_s);
        break;
    }
    case XC_GGA_X_PBE:
    {
        const int flag = 0;
        XC_Functional::pbex(rho_scaled, grho_scaled, flag, sx_s, v1x_s, v2x_s);
        break;
    }
    case XC_GGA_X_PBE_R:
    {
        const int flag = 1;
        XC_Functional::pbex(rho_scaled, grho_scaled, flag, sx_s, v1x_s, v2x_s);
        break;
    }
    case XC_GGA_X_PBE_SOL:
    {
        const int flag = 2;
        XC_Functional::pbex(rho_scaled, grho_scaled, flag, sx_s, v1x_s, v2x_s);
        break;
    }
    case XC_HYB_GGA_XC_PBEH:
    {
        const int flag = 0;
        const double dft_exch_weight = 1.0 - hybrid_alpha;
        XC_Functional::pbex(rho_scaled, grho_scaled, flag, sx_s, v1x_s, v2x_s);
        sx_s *= dft_exch_weight;
        v1x_s *= dft_exch_weight;
        v2x_s *= dft_exch_weight;
        break;
    }
    default:
    {
        sx_s = 0.0;
        v1x_s = 0.0;
        v2x_s = 0.0;
        break;
    }
    }
}

} // namespace

void XC_Functional::gcxc(
    const double &rho,
    const double &grho,
    double &sxc,
    double &v1xc,
    double &v2xc)
{
    constexpr double rho_threshold = 1.0e-6;
    constexpr double grho_threshold = 1.0e-10;

    sxc = 0.0;
    v1xc = 0.0;
    v2xc = 0.0;

    if (rho <= rho_threshold || grho < grho_threshold)
    {
        return;
    }

    const double alpha = XC_Functional::hybrid_alpha;
    for (const int id : func_id)
    {
        double s = 0.0;
        double v1 = 0.0;
        double v2 = 0.0;

        const bool handled_exch = try_eval_unpolarized_exchange(id, rho, grho, s, v1, v2);
        if (!handled_exch)
        {
            const bool handled_corr = try_eval_unpolarized_corr_or_hybrid(id, rho, grho, alpha, s, v1, v2);
            if (!handled_corr)
            {
                const std::string err_msg
                    = "functional unfinished in " + std::string(__FILE__) + " line " + std::to_string(__LINE__);
                throw std::domain_error(err_msg);
            }
        }

        sxc += s;
        v1xc += v1;
        v2xc += v2;
    }
}

void XC_Functional::gcx_spin(
    double rhoup,
    double rhodw,
    double grhoup2,
    double grhodw2,
    double &sx,
    double &v1xup,
    double &v1xdw,
    double &v2xup,
    double &v2xdw)
{
    constexpr double rho_threshold = 1.0e-10;

    sx = 0.0;
    v1xup = 0.0;
    v1xdw = 0.0;
    v2xup = 0.0;
    v2xdw = 0.0;

    const double rho_tot = rhoup + rhodw;
    if (rho_tot <= rho_threshold || func_id.empty())
    {
        return;
    }

    const int exch_id = func_id[0];
    const double alpha = XC_Functional::hybrid_alpha;
    double sxup = 0.0;
    double sxdw = 0.0;
    eval_spin_exchange_channel(exch_id, rhoup, grhoup2, alpha, sxup, v1xup, v2xup);
    eval_spin_exchange_channel(exch_id, rhodw, grhodw2, alpha, sxdw, v1xdw, v2xdw);

    // Oliver-Perdew spin scaling E_x[rho_up, rho_dw] = 0.5 * (E_x[2*rho_up] + E_x[2*rho_dw])
    // introduces a 0.5 factor on total energy density and a 2.0 chain-rule factor on d / d(|grad rho_s|^2).
    // Note: XC_GGA_X_B88 historically passes through this shared post-scaling as well (covered by XCTest_BP_SPN).
    sx = 0.5 * (sxup + sxdw);
    v2xup *= 2.0;
    v2xdw *= 2.0;
}

void XC_Functional::gcc_spin(
    double rho,
    double &zeta,
    double grho,
    double &sc,
    double &v1cup,
    double &v1cdw,
    double &v2c)
{
    constexpr double small_threshold = 1.0e-10;
    constexpr double zeta_margin = 1.0e-6;

    sc = 0.0;
    v1cup = 0.0;
    v1cdw = 0.0;
    v2c = 0.0;

    const double abs_zeta = std::abs(zeta);
    const double abs_grho = std::abs(grho);
    const double grad_norm = std::sqrt(abs_grho);
    if (abs_zeta - 1.0 > small_threshold || rho <= small_threshold || grad_norm <= small_threshold)
    {
        return;
    }

    // Clamp |zeta| <= 1 - zeta_margin in place (callers reuse the clamped polarization).
    const double max_abs_zeta = 1.0 - zeta_margin;
    const double clamped_mag = std::min(abs_zeta, max_abs_zeta);
    zeta = (zeta > 0.0) ? clamped_mag : -clamped_mag;

    if (func_id.empty())
    {
        return;
    }

    if (func_id[0] == XC_HYB_GGA_XC_PBEH)
    {
        const int pbe_flag = 1;
        XC_Functional::pbec_spin(rho, zeta, grho, pbe_flag, sc, v1cup, v1cdw, v2c);
        return;
    }

    const int corr_id = (func_id.size() > 1) ? func_id[1] : func_id[0];
    switch (corr_id)
    {
    case XC_GGA_C_P86:
    {
        XC_Functional::perdew86_spin(rho, zeta, grho, sc, v1cup, v1cdw, v2c);
        break;
    }
    case XC_GGA_C_PW91:
    {
        ModuleBase::WARNING_QUIT(
            "XC_Functional::gcc_spin",
            "Spin-polarized built-in PW91 correlation is unsupported; please use LibXC instead.");
        break;
    }
    case XC_GGA_C_PBE:
    {
        const int pbe_flag = 1;
        XC_Functional::pbec_spin(rho, zeta, grho, pbe_flag, sc, v1cup, v1cdw, v2c);
        break;
    }
    case XC_GGA_C_PBE_SOL:
    {
        const int pbesol_flag = 2;
        XC_Functional::pbec_spin(rho, zeta, grho, pbesol_flag, sc, v1cup, v1cdw, v2c);
        break;
    }
    default:
    {
        break;
    }
    }
}
