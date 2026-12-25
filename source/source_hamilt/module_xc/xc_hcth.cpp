// HCTH/120 generalized-gradient exchange-correlation functional (spin-unpolarized):
//   - F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy,
//     J. Chem. Phys. 109, 6264 (1998)
//   - A. D. Boese, N. L. Doltsinis, N. C. Handy, and M. Sprik,
//     J. Chem. Phys. 112, 1670 (2000), Table II (HCTH/120 coefficients)

#include "xc_functional.h"
#include "xc_math.h"

#include <cmath>

namespace
{

struct HcthChannel
{
    double gamma;
    double c0;
    double c1;
    double c2;
    double c3;
    double c4;
};

// Evaluate g(u) = sum_{m=0}^4 c_m u^m where u = gamma * x^2 / (1 + gamma * x^2),
// along with t = (1 - u) * u * dg/du so that:
//   dg/drho = -(8 / (3 * rho)) * t,  dg/d|grad rho| = (2 / |grad rho|) * t.
void eval_hcth_channel(const double x_sq, const HcthChannel &ch, double &g_val, double &scaled_deriv)
{
    const double gamma_x2 = ch.gamma * x_sq;
    const double inv_denom = 1.0 / (1.0 + gamma_x2);
    const double u = gamma_x2 * inv_denom;

    g_val = ch.c0 + u * (ch.c1 + u * (ch.c2 + u * (ch.c3 + u * ch.c4)));
    const double dg_du = ch.c1 + u * (2.0 * ch.c2 + u * (3.0 * ch.c3 + u * 4.0 * ch.c4));
    scaled_deriv = inv_denom * u * dg_du;
}

} // namespace

void XC_Functional::hcth(
    const double rho,
    const double grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    // HCTH/120 expansion coefficients (Boese et al., JCP 112, 1670 (2000), Table II).
    const HcthChannel exch_channel = {0.004000, 1.09163, -0.747215, 5.07833, -4.10746, 1.17173};
    const HcthChannel corr_same_spin = {0.200000, 0.489508, -0.260699, 0.432917, -1.99247, 2.48531};
    const HcthChannel corr_opp_spin = {0.006000, 0.514730, 6.92982, -24.7073, 23.1098, -11.3234};

    const double one_third = 1.0 / 3.0;
    const double neg_one_third = -1.0 / 3.0;
    const double four_thirds = 4.0 / 3.0;
    const double eight_thirds = 8.0 / 3.0;

    const double two_m13 = std::pow(2.0, neg_one_third);
    const double cbrt_3_over_pi_arg = 3.0 / ModuleBase::PI;
    const double cbrt_3_over_pi = std::pow(cbrt_3_over_pi_arg, one_third);

    // Closed-shell spin density rho_sigma = rho / 2 and reduced gradient
    // x_sigma = |grad rho_sigma| / rho_sigma^(4/3) = 2^(1/3) * |grad rho| / rho^(4/3).
    const double grad_norm = std::sqrt(grho);
    const double rho_13 = std::pow(rho, one_third);
    const double rho_43 = std::pow(rho, four_thirds);
    const double two_13 = 1.259921050;
    const double x_sigma = two_13 * grad_norm / rho_43;
    const double x_sigma_sq = x_sigma * x_sigma;

    // Spin-channel Wigner-Seitz radius r_alpha = (3 / (2 * pi * rho))^(1/3),
    // and total-density Wigner-Seitz radius r_s = 2^(-1/3) * r_alpha.
    const double r_alpha = 0.7815926420 / rho_13;
    const double r_total = two_m13 * r_alpha;
    const double dr_alpha_drho = -0.2605308810 / rho_43;
    const double dr_total_drho = two_m13 * dr_alpha_drho;

    // Uniform-electron-gas PW92 correlation per particle for polarized and unpolarized channels.
    double eps_c_pol = 0.0;
    double deps_c_pol_dr = 0.0;
    xc_math::pw92_interp_deriv(
        r_alpha, 0.0155450, 0.2054800, 14.1189000, 6.1977000, 3.3662000, 0.6251700, eps_c_pol, deps_c_pol_dr);

    double eps_c_unpol = 0.0;
    double deps_c_unpol_dr = 0.0;
    xc_math::pw92_interp_deriv(
        r_total, 0.0310910, 0.2137000, 7.5957000, 3.5876000, 1.6382000, 0.4929400, eps_c_unpol, deps_c_unpol_dr);

    // Uniform-gas energy densities and their density derivatives:
    //   e_x = -(3/4) * (3/pi)^(1/3) * rho^(4/3),
    //   e_{c,ss} = rho * eps_c(r_alpha, 1),
    //   e_{c,ab} = rho * eps_c(r_total, 0) - e_{c,ss}.
    const double e_x = -0.75 * cbrt_3_over_pi * rho_43;
    const double de_x_drho = -cbrt_3_over_pi * rho_13;

    const double e_css = rho * eps_c_pol;
    const double e_cab = rho * eps_c_unpol - e_css;
    const double de_css_drho = eps_c_pol + rho * deps_c_pol_dr * dr_alpha_drho;
    const double de_cab_drho = eps_c_unpol + rho * deps_c_unpol_dr * dr_total_drho - de_css_drho;

    double g_x = 0.0;
    double t_x = 0.0;
    eval_hcth_channel(x_sigma_sq, exch_channel, g_x, t_x);

    double g_css = 0.0;
    double t_css = 0.0;
    eval_hcth_channel(x_sigma_sq, corr_same_spin, g_css, t_css);

    double g_cab = 0.0;
    double t_cab = 0.0;
    eval_hcth_channel(x_sigma_sq, corr_opp_spin, g_cab, t_cab);

    const double rho_scale = -eight_thirds / rho;
    const double dg_x_drho = rho_scale * t_x;
    const double dg_css_drho = rho_scale * t_css;
    const double dg_cab_drho = rho_scale * t_cab;

    const double grad_scale = 2.0 / grad_norm;
    const double dg_x_dgrad = grad_scale * t_x;
    const double dg_css_dgrad = grad_scale * t_css;
    const double dg_cab_dgrad = grad_scale * t_cab;

    sx = e_x * g_x + e_css * g_css + e_cab * g_cab;
    v1x = de_x_drho * g_x + e_x * dg_x_drho + de_css_drho * g_css + e_css * dg_css_drho + de_cab_drho * g_cab
          + e_cab * dg_cab_drho;
    v2x = (e_x * dg_x_dgrad + e_css * dg_css_dgrad + e_cab * dg_cab_dgrad) / grad_norm;
}

void XC_Functional::pwcorr(
    const double r,
    const double c[],
    double &g,
    double &dg)
{
    xc_math::pw92_interp_deriv(r, c[1], c[2], c[3], c[4], c[5], c[6], g, dg);
}
