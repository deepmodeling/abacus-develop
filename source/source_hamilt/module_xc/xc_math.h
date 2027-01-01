#ifndef ABACUS_XC_MATH_H
#define ABACUS_XC_MATH_H

#include <cmath>
#include <base/macros/macros.h>

// Pointwise exchange-correlation kernels shared by host and device code.
// All energies and potentials are returned in Hartree atomic units.
namespace xc_math
{

// Spin-polarized Dirac-Slater exchange energy per particle and spin potentials:
// P. A. M. Dirac, Proc. Camb. Phil. Soc. 26, 376 (1930);
// J. C. Slater, Phys. Rev. 81, 385 (1951);
// U. von Barth and L. Hedin, J. Phys. C 5, 1629 (1972).
AT_HOST_DEVICE inline void slater_spin_scaled(const double rho,
                                              const double zeta,
                                              const double alpha_scale,
                                              double& ex,
                                              double& vxup,
                                              double& vxdw)
{
    // -(9/8) * (3/pi)^(1/3) in Hartree * bohr.
    const double slater_prefactor = -1.107838149573033610;
    const double one_third = 1.0 / 3.0;
    const double four_thirds = 4.0 / 3.0;

    const double scaled_up = (1.0 + zeta) * rho;
    const double scaled_dw = (1.0 - zeta) * rho;
    const double up_cbrt = pow(scaled_up, one_third);
    const double dw_cbrt = pow(scaled_dw, one_third);

    const double coeff = slater_prefactor * alpha_scale;
    const double ex_up = coeff * up_cbrt;
    const double ex_dw = coeff * dw_cbrt;

    vxup = four_thirds * ex_up;
    vxdw = four_thirds * ex_dw;
    ex = 0.5 * ((1.0 + zeta) * ex_up + (1.0 - zeta) * ex_dw);
}

// Kohn-Sham spin-polarized Dirac exchange (Slater alpha = 2/3).
AT_HOST_DEVICE inline void slater_spin(const double& rho,
                                       const double& zeta,
                                       double& ex,
                                       double& vxup,
                                       double& vxdw)
{
    const double ks_alpha = 2.0 / 3.0;
    slater_spin_scaled(rho, zeta, ks_alpha, ex, vxup, vxdw);
}

// Perdew-Wang (1992) analytic correlation ansatz G(rs) and radial potential
// v_G(rs) = G(rs) - (rs / 3) * dG/drs:
// J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992), Eq. (10).
AT_HOST_DEVICE inline void pw92_interp_pot(const double rs,
                                           const double a,
                                           const double alpha1,
                                           const double beta1,
                                           const double beta2,
                                           const double beta3,
                                           const double beta4,
                                           double& g,
                                           double& vg)
{
    const double sqrt_rs = sqrt(rs);
    const double rs_32 = rs * sqrt_rs;
    const double rs_sq = rs * rs;

    const double q1 = 2.0 * a * (beta1 * sqrt_rs + beta2 * rs + beta3 * rs_32 + beta4 * rs_sq);
    const double rs_dq1 = a * (beta1 * sqrt_rs + 2.0 * beta2 * rs + 3.0 * beta3 * rs_32 + 4.0 * beta4 * rs_sq);
    const double log_arg = 1.0 + 1.0 / q1;
    const double log_term = log(log_arg);

    g = -2.0 * a * (1.0 + alpha1 * rs) * log_term;
    vg = -2.0 * a * (1.0 + (2.0 / 3.0) * alpha1 * rs) * log_term
         - (2.0 / 3.0) * a * (1.0 + alpha1 * rs) * rs_dq1 / (q1 * (q1 + 1.0));
}

// Perdew-Wang (1992) Eq. (10) G(rs) and derivative dG/drs with respect to rs.
AT_HOST_DEVICE inline void pw92_interp_deriv(const double rs,
                                             const double a,
                                             const double alpha1,
                                             const double beta1,
                                             const double beta2,
                                             const double beta3,
                                             const double beta4,
                                             double& g,
                                             double& dg_drs)
{
    const double sqrt_rs = sqrt(rs);
    const double rs_32 = rs * sqrt_rs;
    const double rs_sq = rs * rs;

    const double poly = beta1 * sqrt_rs + beta2 * rs + beta3 * rs_32 + beta4 * rs_sq;
    const double dpoly_drs = 0.5 * beta1 / sqrt_rs + beta2 + 1.5 * beta3 * sqrt_rs + 2.0 * beta4 * rs;
    const double log_arg = 1.0 + 1.0 / (2.0 * a * poly);
    const double log_term = log(log_arg);

    g = -2.0 * a * (1.0 + alpha1 * rs) * log_term;
    dg_drs = (1.0 + alpha1 * rs) * dpoly_drs / (poly * poly * log_arg) - 2.0 * a * alpha1 * log_term;
}

// von Barth-Hedin spin interpolation function f(zeta) and derivative df/dzeta.
AT_HOST_DEVICE inline void spin_interp_fz(const double zeta, double& fz, double& dfz)
{
    const double one_third = 1.0 / 3.0;
    const double four_thirds = 4.0 / 3.0;
    const double two_43 = pow(2.0, four_thirds);
    const double denom = two_43 - 2.0;

    const double up = 1.0 + zeta;
    const double dw = 1.0 - zeta;
    const double up_43 = pow(up, four_thirds);
    const double dw_43 = pow(dw, four_thirds);
    const double up_13 = pow(up, one_third);
    const double dw_13 = pow(dw, one_third);

    fz = (up_43 + dw_43 - 2.0) / denom;
    dfz = four_thirds * (up_13 - dw_13) / denom;
}

// Perdew-Wang (1992) spin-polarized correlation energy and potentials:
// J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992), Eqs. (9)-(10), Table I.
AT_HOST_DEVICE inline void pw_spin(const double& rs,
                                   const double& zeta,
                                   double& ec,
                                   double& vcup,
                                   double& vcdw)
{
    // Table I parameters: unpolarized, ferromagnetic, and negative spin stiffness.
    double ec_unpol = 0.0;
    double vc_unpol = 0.0;
    pw92_interp_pot(rs, 0.0310910, 0.213700, 7.59570, 3.58760, 1.63820, 0.492940, ec_unpol, vc_unpol);

    double ec_pol = 0.0;
    double vc_pol = 0.0;
    pw92_interp_pot(rs, 0.0155450, 0.205480, 14.11890, 6.19770, 3.36620, 0.625170, ec_pol, vc_pol);

    double neg_alpha_c = 0.0;
    double neg_valpha_c = 0.0;
    pw92_interp_pot(rs, 0.0168870, 0.111250, 10.3570, 3.62310, 0.880260, 0.496710, neg_alpha_c, neg_valpha_c);
    const double alpha_c = -neg_alpha_c;
    const double valpha_c = -neg_valpha_c;

    double fz = 0.0;
    double dfz = 0.0;
    spin_interp_fz(zeta, fz, dfz);

    // f''(0) = 4 / (9 * (2^(1/3) - 1)) as tabulated in Perdew-Wang (1992).
    const double fz_curv0 = 1.7099210;
    const double zeta_sq = zeta * zeta;
    const double zeta_3 = zeta_sq * zeta;
    const double zeta_4 = zeta_sq * zeta_sq;
    const double one_minus_z4 = 1.0 - zeta_4;
    const double delta_ec = ec_pol - ec_unpol;
    const double delta_vc = vc_pol - vc_unpol;

    ec = ec_unpol + (alpha_c / fz_curv0) * fz * one_minus_z4 + delta_ec * fz * zeta_4;

    const double v_radial = vc_unpol + (valpha_c / fz_curv0) * fz * one_minus_z4 + delta_vc * fz * zeta_4;
    const double dec_dzeta = (alpha_c / fz_curv0) * (dfz * one_minus_z4 - 4.0 * fz * zeta_3)
                             + delta_ec * (dfz * zeta_4 + 4.0 * fz * zeta_3);

    vcup = v_radial + (1.0 - zeta) * dec_dzeta;
    vcdw = v_radial - (1.0 + zeta) * dec_dzeta;
}

// Gradient-only exchange enhancement for PBE (iflag=0), revPBE (iflag=1),
// and PBEsol (iflag=2):
// J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996);
// Y. Zhang and W. Yang, Phys. Rev. Lett. 80, 890 (1998);
// J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008).
AT_HOST_DEVICE inline void pbex(const double& rho,
                                const double& grho,
                                const int& iflag,
                                double& sx,
                                double& v1x,
                                double& v2x)
{
    const double one_third = 1.0 / 3.0;
    const double four_thirds = 4.0 / 3.0;
    const double pi = 3.14159265358979323846;
    const double ex_prefactor = -0.75 / pi;
    // (3 * pi^2)^(1/3)
    const double kf_factor = 3.0936677262801360;

    const double kappa_table[3] = {0.8040, 1.24500, 0.8040};
    const double mu_pbe = 0.2195149727645171;
    const double mu_pbesol = 10.0 / 81.0;
    const double mu_table[3] = {mu_pbe, mu_pbe, mu_pbesol};

    const double kappa = kappa_table[iflag];
    const double mu = mu_table[iflag];

    const double grad_norm = sqrt(grho);
    const double rho_13 = pow(rho, one_third);
    const double kf = kf_factor * rho_13;
    const double inv_two_kf = 0.5 / kf;
    const double s = grad_norm * inv_two_kf / rho;
    const double s_sq = s * s;

    // Enhancement increment F_x(s) - 1 = kappa - kappa / (1 + mu * s^2 / kappa).
    const double denom = 1.0 + (mu / kappa) * s_sq;
    const double fx_inc = kappa - kappa / denom;
    const double dfx_ds = 2.0 * mu * s / (denom * denom);

    const double ex_unif = ex_prefactor * kf;
    const double dex_unif_drho_times_rho = one_third * ex_unif;
    const double rho_ds_drho = -four_thirds * s;

    const double eps_x_grad = ex_unif * fx_inc;
    v1x = eps_x_grad + dex_unif_drho_times_rho * fx_inc + ex_unif * dfx_ds * rho_ds_drho;
    v2x = ex_unif * dfx_ds * inv_two_kf / grad_norm;
    sx = rho * eps_x_grad;
}

// Spin-polarized PBE/PBEsol gradient correlation increment H(rs, zeta, t):
// J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996);
// J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008).
AT_HOST_DEVICE inline void pbec_spin(double rho,
                                     double zeta,
                                     double grho,
                                     const int& iflag,
                                     double& sc,
                                     double& v1cup,
                                     double& v1cdw,
                                     double& v2c)
{
    const double gamma = 0.0310910;
    const double beta_table[3] = {0.0, 0.06672455060314922, 0.0460000};
    const double beta = beta_table[iflag];

    const double one_third = 1.0 / 3.0;
    const double two_thirds = 2.0 / 3.0;
    const double neg_one_third = -1.0 / 3.0;
    // (3 / (4 * pi))^(1/3), (9 * pi / 4)^(1/3), and sqrt(4 / pi).
    const double rs_factor = 0.62035049089940;
    const double kf_factor = 1.9191582926775130;
    const double ks_factor = 1.1283791670955130;

    const double rho_13 = pow(rho, one_third);
    const double rs = rs_factor / rho_13;

    double ec = 0.0;
    double vcup = 0.0;
    double vcdw = 0.0;
    pw_spin(rs, zeta, ec, vcup, vcdw);

    const double kf = kf_factor / rs;
    const double sqrt_kf = sqrt(kf);
    const double ks = ks_factor * sqrt_kf;

    const double up = 1.0 + zeta;
    const double dw = 1.0 - zeta;
    const double up_23 = pow(up, two_thirds);
    const double dw_23 = pow(dw, two_thirds);
    const double phi = 0.5 * (up_23 + dw_23);
    const double phi_sq = phi * phi;
    const double phi_3 = phi_sq * phi;

    const double up_m13 = pow(up, neg_one_third);
    const double dw_m13 = pow(dw, neg_one_third);
    const double dphi_dzeta = (up_m13 - dw_m13) / 3.0;

    const double grad_norm = sqrt(grho);
    const double t = grad_norm / (2.0 * phi * ks * rho);
    const double t_sq = t * t;

    const double exp_arg = -ec / (gamma * phi_3);
    const double exp_val = exp(exp_arg);
    const double a_func = (beta / gamma) / (exp_val - 1.0);

    const double y = a_func * t_sq;
    const double denom_poly = 1.0 + y + y * y;
    const double rational_p = (1.0 + y) / denom_poly;
    const double rational_q = y * y * (2.0 + y) / (denom_poly * denom_poly);

    const double log_arg = 1.0 + (beta / gamma) * t_sq * rational_p;
    const double log_val = log(log_arg);
    const double h0 = gamma * phi_3 * log_val;

    const double bf_up = exp_val * (vcup - ec) / phi_3;
    const double bf_dw = exp_val * (vcdw - ec) / phi_3;
    const double pre_rho = beta * t_sq * phi_3 / log_arg;
    const double dh0_up = pre_rho * (-(7.0 / 3.0) * rational_p - rational_q * (a_func * bf_up / beta - 7.0 / 3.0));
    const double dh0_dw = pre_rho * (-(7.0 / 3.0) * rational_p - rational_q * (a_func * bf_dw / beta - 7.0 / 3.0));

    const double phi_deriv_core
        = 3.0 * h0 / phi
          - (beta * t_sq * phi_sq / log_arg)
                * (2.0 * rational_p - rational_q * (3.0 * a_func * exp_val * ec / (phi_3 * beta) + 2.0));
    const double dh0_zup = phi_deriv_core * dphi_dzeta * dw;
    const double dh0_zdw = -phi_deriv_core * dphi_dzeta * up;

    sc = rho * h0;
    v1cup = h0 + dh0_up + dh0_zup;
    v1cdw = h0 + dh0_dw + dh0_zdw;
    v2c = (beta * phi / (2.0 * ks * ks * rho)) * (rational_p - rational_q) / log_arg;
}

} // namespace xc_math

#endif // ABACUS_XC_MATH_H
