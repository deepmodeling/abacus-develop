// Pointwise LDA / LSDA functional dispatchers (also used for the homogeneous
// baseline of built-in GGA and hybrid functionals).

#ifdef __LIBXC
#include <xc_funcs.h>
#endif

#include "xc_functional.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace
{

// Wigner-Seitz radius factor (3 / (4 * pi))^(1/3).
constexpr double WIGNER_SEITZ_PREFACTOR = 0.62035049089940;

double wigner_seitz_radius(const double rho)
{
    const double one_third = 1.0 / 3.0;
    const double rho_cbrt = std::pow(rho, one_third);
    return WIGNER_SEITZ_PREFACTOR / rho_cbrt;
}

} // namespace

void XC_Functional::xc(const double &rho, double &exc, double &vxc)
{
    exc = 0.0;
    vxc = 0.0;

    const double rs = wigner_seitz_radius(rho);

    for (const int id : func_id)
    {
        double e = 0.0;
        double v = 0.0;

        switch (id)
        {
        case XC_LDA_X:
        case XC_GGA_X_PBE:
        case XC_GGA_X_PBE_R:
        case XC_GGA_X_PBE_SOL:
        case XC_GGA_X_WC:
        case XC_GGA_X_B88:
        case XC_GGA_X_PW91:
        {
            XC_Functional::slater(rs, e, v);
            break;
        }
        case XC_HYB_GGA_XC_PBEH:
        {
            double ex = 0.0;
            double vx = 0.0;
            double ec = 0.0;
            double vc = 0.0;
            XC_Functional::slater(rs, ex, vx);
            XC_Functional::pw(rs, 0, ec, vc);
            const double dft_exch_weight = 1.0 - XC_Functional::hybrid_alpha;
            e = dft_exch_weight * ex + ec;
            v = dft_exch_weight * vx + vc;
            break;
        }
        case XC_GGA_C_PBE:
        case XC_GGA_C_PW91:
        case XC_LDA_C_PW:
        case XC_GGA_C_PBE_SOL:
        {
            XC_Functional::pw(rs, 0, e, v);
            break;
        }
        case XC_LDA_C_PZ:
        case XC_GGA_C_P86:
        {
            XC_Functional::pz(rs, 0, e, v);
            break;
        }
        case XC_GGA_C_LYP:
        {
            XC_Functional::lyp(rs, e, v);
            break;
        }
        default:
        {
            e = 0.0;
            v = 0.0;
            break;
        }
        }

        exc += e;
        vxc += v;
    }
}

void XC_Functional::xc_spin(
    const double &rho,
    const double &zeta,
    double &exc,
    double &vxcup,
    double &vxcdw)
{
    exc = 0.0;
    vxcup = 0.0;
    vxcdw = 0.0;

    const double rs = wigner_seitz_radius(rho);

    for (const int id : func_id)
    {
        double e = 0.0;
        double vup = 0.0;
        double vdw = 0.0;

        switch (id)
        {
        case XC_LDA_X:
        case XC_GGA_X_PBE:
        case XC_GGA_X_PBE_R:
        case XC_GGA_X_PBE_SOL:
        case XC_GGA_X_WC:
        case XC_GGA_X_B88:
        case XC_GGA_X_PW91:
        {
            XC_Functional::slater_spin(rho, zeta, e, vup, vdw);
            break;
        }
        case XC_HYB_GGA_XC_PBEH:
        {
            double ex = 0.0;
            double vupx = 0.0;
            double vdwx = 0.0;
            double ec = 0.0;
            double vupc = 0.0;
            double vdwc = 0.0;
            XC_Functional::slater_spin(rho, zeta, ex, vupx, vdwx);
            XC_Functional::pw_spin(rs, zeta, ec, vupc, vdwc);
            const double dft_exch_weight = 1.0 - XC_Functional::hybrid_alpha;
            e = dft_exch_weight * ex + ec;
            vup = dft_exch_weight * vupx + vupc;
            vdw = dft_exch_weight * vdwx + vdwc;
            break;
        }
        case XC_LDA_C_PZ:
        case XC_GGA_C_P86:
        {
            XC_Functional::pz_spin(rs, zeta, e, vup, vdw);
            break;
        }
        case XC_GGA_C_PBE:
        case XC_GGA_C_PBE_SOL:
        case XC_LDA_C_PW:
        {
            XC_Functional::pw_spin(rs, zeta, e, vup, vdw);
            break;
        }
        default:
        {
            const std::string err_msg
                = "functional unfinished in " + std::string(__FILE__) + " line " + std::to_string(__LINE__);
            throw std::domain_error(err_msg);
        }
        }

        exc += e;
        vxcup += vup;
        vxcdw += vdw;
    }
}
