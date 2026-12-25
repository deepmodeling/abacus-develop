// Homogeneous electron gas (LDA) correlation functionals in Hartree atomic units:
//   - pw / pw_spin: J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)
//   - pz / pz_polarized / pz_spin: J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981);
//     G. Ortiz and P. Ballone, Phys. Rev. B 50, 1391 (1994)
//   - lyp: C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988) (uniform limit)
//   - vwn: S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)
//   - wigner: E. P. Wigner, Trans. Faraday Soc. 34, 678 (1938)
//   - hl: L. Hedin and B. I. Lundqvist, J. Phys. C 4, 2064 (1971)
//   - gl: O. Gunnarsson and B. I. Lundqvist, Phys. Rev. B 13, 4274 (1976)

#include "xc_functional.h"
#include "xc_math.h"

#include <cmath>

namespace
{

struct PzChannelParams
{
    double a;
    double b;
    double c;
    double d;
    double gamma;
    double beta1;
    double beta2;
};

void eval_pz_channel(const double rs, const PzChannelParams &p, double &ec, double &vc)
{
    if (rs < 1.0)
    {
        // High-density Gell-Mann-Brueckner expansion (rs < 1).
        const double ln_rs = std::log(rs);
        ec = p.a * ln_rs + p.b + p.c * rs * ln_rs + p.d * rs;
        vc = p.a * ln_rs + (p.b - p.a / 3.0) + (2.0 / 3.0) * p.c * rs * ln_rs
             + ((2.0 * p.d - p.c) / 3.0) * rs;
        return;
    }

    // Padé-sqrt(rs) parameterization for metallic and low densities (rs >= 1).
    const double sqrt_rs = std::sqrt(rs);
    const double denom = 1.0 + p.beta1 * sqrt_rs + p.beta2 * rs;
    const double numer_pot = 1.0 + (7.0 / 6.0) * p.beta1 * sqrt_rs + (4.0 / 3.0) * p.beta2 * rs;
    ec = p.gamma / denom;
    vc = ec * numer_pot / denom;
}

} // namespace

void XC_Functional::pw(
    const double &rs,
    const int &iflag,
    double &ec,
    double &vc)
{
    const double a = 0.0310910;
    const double b1 = 7.59570;
    const double b2 = 3.58760;
    const double a1_table[2] = {0.213700, 0.0264810};
    const double b3_table[2] = {1.63820, -0.466470};
    const double b4_table[2] = {0.492940, 0.133540};

    if (iflag == 1 && rs < 1.0)
    {
        const double c0 = a;
        const double c1 = 0.0466440;
        const double c2 = 0.006640;
        const double c3 = 0.010430;
        const double ln_rs = std::log(rs);
        ec = c0 * ln_rs - c1 + c2 * rs * ln_rs - c3 * rs;
        vc = c0 * ln_rs - (c1 + c0 / 3.0) + (2.0 / 3.0) * c2 * rs * ln_rs - ((2.0 * c3 + c2) / 3.0) * rs;
        return;
    }

    if (iflag == 1 && rs > 100.0)
    {
        const double d0 = 0.43350;
        const double d1 = 1.44080;
        const double rs_32 = std::pow(rs, 1.5);
        ec = -d0 / rs + d1 / rs_32;
        vc = -(4.0 / 3.0) * d0 / rs + 1.5 * d1 / rs_32;
        return;
    }

    const double alpha1 = a1_table[iflag];
    const double beta3 = b3_table[iflag];
    const double beta4 = b4_table[iflag];
    xc_math::pw92_interp_pot(rs, a, alpha1, b1, b2, beta3, beta4, ec, vc);
}

void XC_Functional::pz(
    const double &rs,
    const int &iflag,
    double &ec,
    double &vc)
{
    // iflag = 0: Perdew-Zunger (1981); iflag = 1: Ortiz-Ballone (1994).
    const PzChannelParams params_table[2] = {
        {0.0311, -0.048, 0.0020, -0.0116, -0.1423, 1.0529, 0.3334},
        {0.031091, -0.046644, 0.00419, -0.00983, -0.103756, 0.56371, 0.27358},
    };
    eval_pz_channel(rs, params_table[iflag], ec, vc);
}

void XC_Functional::lyp(const double &rs, double &ec, double &vc)
{
    // Homogeneous-gas limit of Lee-Yang-Parr correlation:
    // eps_c(rs) = -a / (1 + d_rs * rs) * (1 + b_eff * exp(-c_rs * rs)),
    // with pi43 = (4 * pi / 3)^(1/3) and b_eff = b * (3/10) * (3*pi^2)^(2/3).
    const double a = 0.04918;
    const double b_eff = 0.1320 * 2.87123400018819108;
    const double pi43 = 1.61199195401647;
    const double c_rs = 0.2533 * pi43;
    const double d_rs = 0.349 * pi43;

    const double exp_arg = -c_rs * rs;
    const double exp_term = b_eff * std::exp(exp_arg);
    const double inv_denom = 1.0 / (1.0 + d_rs * rs);

    ec = -a * inv_denom * (1.0 + exp_term);
    vc = ec - (rs / 3.0) * a * inv_denom * (d_rs * inv_denom + exp_term * (d_rs * inv_denom + c_rs));
}

void XC_Functional::vwn(const double &rs, double &ec, double &vc)
{
    // Vosko-Wilk-Nusair (1980) V paramagnetic parameterization (A in Hartree).
    const double a = 0.0310907;
    const double b = 3.72744;
    const double c = 12.9352;
    const double x0 = -0.10498;

    const double x = std::sqrt(rs);
    const double q_arg = 4.0 * c - b * b;
    const double q = std::sqrt(q_arg);
    const double x_poly = rs + b * x + c;
    const double x0_poly = x0 * x0 + b * x0 + c;

    const double atan_arg = q / (2.0 * x + b);
    const double atan_val = std::atan(atan_arg);
    const double dx0 = x - x0;

    const double log_main_arg = rs / x_poly;
    const double log_main = std::log(log_main_arg);
    const double log_shift_arg = (dx0 * dx0) / x_poly;
    const double log_shift = std::log(log_shift_arg);

    const double c1 = 2.0 * b / q;
    const double c2 = b * x0 / x0_poly;
    const double c3 = 2.0 * (2.0 * x0 + b) / q;
    ec = a * (log_main + c1 * atan_val - c2 * (log_shift + c3 * atan_val));

    // vc = ec - (x / 6) * d(ec)/dx, since rs = x^2 => drs/dx = 2*x.
    const double dx_poly = 2.0 * x + b;
    const double denom_atan = dx_poly * dx_poly + q * q;
    const double d_main = 2.0 / x - dx_poly / x_poly - 4.0 * b / denom_atan;
    const double d_shift = 2.0 / dx0 - dx_poly / x_poly - 4.0 * (2.0 * x0 + b) / denom_atan;
    vc = ec - (x * a / 6.0) * (d_main - c2 * d_shift);
}

void XC_Functional::wigner(const double &rs, double &ec, double &vc)
{
    // (3 / (4 * pi))^(1/3)
    const double rs_factor = 0.6203504908994;
    const double rho_13 = rs_factor / rs;
    const double denom = 1.0 + 12.570 * rho_13;

    ec = -0.7380 * rho_13 * (0.9590 / denom);
    vc = -rho_13 * ((0.9436560 + 8.89630 * rho_13) / (denom * denom));
}

void XC_Functional::hl(const double &rs, double &ec, double &vc)
{
    // Hedin-Lundqvist (1971) paramagnetic correlation: c_p = 0.0225 Ha, r_p = 21.
    const double cp = 0.02250;
    const double rp = 21.0;
    const double x = rs / rp;
    const double log_arg = 1.0 + 1.0 / x;
    const double log_val = std::log(log_arg);
    const double x_sq = x * x;
    const double x_3 = x_sq * x;

    ec = -cp * ((1.0 + x_3) * log_val + 0.5 * x - x_sq - 1.0 / 3.0);
    vc = -cp * log_val;
}

void XC_Functional::gl(const double &rs, double &ec, double &vc)
{
    // Gunnarsson-Lundqvist (1976) correlation: c = 0.0333 Ha, r = 11.4.
    const double c_gl = 0.0333;
    const double r_gl = 11.4;
    const double x = rs / r_gl;
    const double log_arg = 1.0 + 1.0 / x;
    const double log_val = std::log(log_arg);
    const double x_sq = x * x;
    const double x_3 = x_sq * x;

    ec = -c_gl * ((1.0 + x_3) * log_val - 1.0 / 3.0 + x * (0.5 - x));
    vc = -c_gl * log_val;
}

void XC_Functional::pw_spin(
    const double &rs,
    const double &zeta,
    double &ec,
    double &vcup,
    double &vcdw)
{
    xc_math::pw_spin(rs, zeta, ec, vcup, vcdw);
}

void XC_Functional::pz_spin(
    const double &rs,
    const double &zeta,
    double &ec,
    double &vcup,
    double &vcdw)
{
    double ec_unpol = 0.0;
    double vc_unpol = 0.0;
    XC_Functional::pz(rs, 0, ec_unpol, vc_unpol);

    double ec_pol = 0.0;
    double vc_pol = 0.0;
    XC_Functional::pz_polarized(rs, ec_pol, vc_pol);

    double fz = 0.0;
    double dfz = 0.0;
    xc_math::spin_interp_fz(zeta, fz, dfz);

    const double delta_ec = ec_pol - ec_unpol;
    const double delta_vc = vc_pol - vc_unpol;
    ec = ec_unpol + fz * delta_ec;
    vcup = vc_unpol + fz * delta_vc + delta_ec * dfz * (1.0 - zeta);
    vcdw = vc_unpol + fz * delta_vc - delta_ec * dfz * (1.0 + zeta);
}

void XC_Functional::pz_polarized(const double &rs, double &ec, double &vc)
{
    // Perdew-Zunger (1981) ferromagnetic parameterization.
    const PzChannelParams polarized_params = {
        0.015550,
        -0.02690,
        0.00070,
        -0.00480,
        -0.08430,
        1.39810,
        0.26110,
    };
    eval_pz_channel(rs, polarized_params, ec, vc);
}
