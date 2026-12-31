// Generalized-gradient approximation (GGA) correlation functionals in Hartree atomic units:
//   - Perdew86 (perdew86, perdew86_spin): J. P. Perdew, Phys. Rev. B 33, 8822 (1986)
//   - PW91 correlation (ggac): J. P. Perdew et al., Phys. Rev. B 46, 6671 (1992)
//   - PBE / PBEsol correlation (pbec, pbec_spin): J. P. Perdew, K. Burke, and M. Ernzerhof,
//     Phys. Rev. Lett. 77, 3865 (1996); J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)
//   - Closed-shell LYP gradient correlation (glyp): C. Lee, W. Yang, and R. G. Parr,
//     Phys. Rev. B 37, 785 (1988); B. Miehlich et al., Chem. Phys. Lett. 157, 200 (1989)

#include "xc_functional.h"
#include "xc_math.h"

#include <cassert>
#include <cmath>

namespace
{

// Wigner-Seitz radius prefactor (3 / (4 * pi))^(1/3).
constexpr double WIGNER_SEITZ_PREFACTOR = 0.62035049089940;
// Fermi wavevector prefactor from rs: (9 * pi / 4)^(1/3).
constexpr double KF_FROM_RS_PREFACTOR = 1.9191582926775130;
// Thomas-Fermi screening prefactor: sqrt(4 / pi).
constexpr double KS_FROM_SQRT_KF_PREFACTOR = 1.1283791670955130;

// Spin-unpolarized Perdew86 gradient correlation core (Phys. Rev. B 33, 8822 (1986), Eqs. (4)-(9)):
//   S_0(rho, grho) = (grho / rho^(4/3)) * C(rs) * exp(-Phi),
//   Phi = f_tilde * (C(inf) / C(rs)) * sqrt(grho) / rho^(7/6),  with f_tilde = 0.192 (Eq. (9)).
void eval_perdew86_unpolarized(
    const double rho,
    const double grho,
    double &sc0,
    double &dsc0_drho,
    double &v2c0)
{
    constexpr double c1 = 0.001667;
    constexpr double c2 = 0.002568;
    constexpr double c_inf = c1 + c2;
    constexpr double a1 = 0.023266;
    constexpr double a2 = 7.389e-6;
    constexpr double b1 = 8.723;
    constexpr double b2 = 0.472;
    constexpr double b3 = 1.0e4 * a2;
    constexpr double f_tilde = 0.192;

    const double rho_cbrt = std::cbrt(rho);
    const double rho_43 = rho * rho_cbrt;
    const double rs = WIGNER_SEITZ_PREFACTOR / rho_cbrt;
    const double rs2 = rs * rs;
    const double rs3 = rs2 * rs;

    const double p_rs = c2 + a1 * rs + a2 * rs2;
    const double q_rs = 1.0 + b1 * rs + b2 * rs2 + b3 * rs3;
    const double c_rs = c1 + p_rs / q_rs;

    const double drs_drho = -rs / (3.0 * rho);
    const double dp_drs = a1 + 2.0 * a2 * rs;
    const double dq_drs = b1 + 2.0 * b2 * rs + 3.0 * b3 * rs2;
    const double dc_drho = ((dp_drs * q_rs - p_rs * dq_drs) / (q_rs * q_rs)) * drs_drho;

    const double rho_76 = rho * std::sqrt(rho_cbrt);
    const double grad_norm = std::sqrt(grho);
    const double phi = f_tilde * (c_inf / c_rs) * grad_norm / rho_76;
    const double neg_phi = -phi;
    const double exp_minus_phi = std::exp(neg_phi);
    const double coeff = c_rs * exp_minus_phi / rho_43;

    sc0 = grho * coeff;
    dsc0_drho = sc0 * ((1.0 + phi) * (dc_drho / c_rs) + ((7.0 / 6.0) * phi - (4.0 / 3.0)) / rho);
    v2c0 = coeff * (2.0 - phi);
}

// Shared logarithmic gradient-correlation term H_0(rho, grho) for unpolarized PW91 (Eq. (13))
// and PBE / PBEsol (Eqs. (7)-(8)):
//   H_0 = gamma * ln(1 + (beta / gamma) * t^2 * P(y)),
//   where y = A * t^2, P(y) = (1 + y) / (1 + y + y^2), A = (beta / gamma) / (exp(-ec / gamma) - 1).
void eval_logarithmic_h0(
    const double rho,
    const double grho,
    const double rs,
    const double ec,
    const double vc,
    const double gamma_val,
    const double beta_val,
    double &h0,
    double &dh0_density_term,
    double &v2_h0)
{
    const double kf = KF_FROM_RS_PREFACTOR / rs;
    const double ks = KS_FROM_SQRT_KF_PREFACTOR * std::sqrt(kf);
    const double t = std::sqrt(grho) / (2.0 * ks * rho);

    const double beta_over_gamma = beta_val / gamma_val;
    const double exp_arg_in = -ec / gamma_val;
    const double exp_arg = std::exp(exp_arg_in);
    const double a_func = beta_over_gamma * (1.0 / (exp_arg - 1.0));
    const double y = a_func * t * t;

    const double denom_pade = 1.0 + y + y * y;
    const double pade = (1.0 + y) / denom_pade;
    const double q_pade = y * y * (2.0 + y) / (denom_pade * denom_pade);

    const double log_arg = 1.0 + beta_over_gamma * t * t * pade;
    h0 = gamma_val * std::log(log_arg);

    const double delta_vc_ec = exp_arg * (vc - ec);
    const double da_term = (a_func * delta_vc_ec) / beta_val;
    dh0_density_term = (beta_val * t * t / log_arg) * (-(7.0 / 3.0) * pade - q_pade * (da_term - (7.0 / 3.0)));
    v2_h0 = (beta_val / (2.0 * ks * ks * rho)) * (pade - q_pade) / log_arg;
}

} // namespace

void XC_Functional::perdew86(
    const double rho,
    const double grho,
    double &sc,
    double &v1c,
    double &v2c)
{
    eval_perdew86_unpolarized(rho, grho, sc, v1c, v2c);
}

void XC_Functional::perdew86_spin(
    double rho,
    double zeta,
    double grho,
    double &sc,
    double &v1cup,
    double &v1cdw,
    double &v2c)
{
    double sc0 = 0.0;
    double dsc0_drho = 0.0;
    double v2c0 = 0.0;
    eval_perdew86_unpolarized(rho, grho, sc0, dsc0_drho, v2c0);

    // Spin-scaling factor d(zeta) from Perdew (1986), Eq. (8):
    //   d(zeta) = 2^(1/3) * sqrt(((1 + zeta) / 2)^(5/3) + ((1 - zeta) / 2)^(5/3)).
    constexpr double two_cbrt = 1.2599210498948732;
    constexpr double two_minus_43 = 0.3968502629920499; // 2^(-4/3)

    const double up_frac = 0.5 * (1.0 + zeta);
    const double dw_frac = 0.5 * (1.0 - zeta);
    const double up_cbrt = std::cbrt(up_frac);
    const double dw_cbrt = std::cbrt(dw_frac);
    const double up_23 = up_cbrt * up_cbrt;
    const double dw_23 = dw_cbrt * dw_cbrt;
    const double up_53 = up_frac * up_23;
    const double dw_53 = dw_frac * dw_23;

    const double sum_53 = up_53 + dw_53;
    const double d_zeta = two_cbrt * std::sqrt(sum_53);
    const double dd_dzeta = (5.0 * two_minus_43 / (3.0 * d_zeta)) * (up_23 - dw_23);

    sc = sc0 / d_zeta;
    const double base_v1 = dsc0_drho / d_zeta;
    const double spin_shift = (sc * dd_dzeta) / (d_zeta * rho);
    v1cup = base_v1 - spin_shift * (1.0 - zeta);
    v1cdw = base_v1 + spin_shift * (1.0 + zeta);
    v2c = v2c0 / d_zeta;
}

void XC_Functional::ggac(
    const double &rho,
    const double &grho,
    double &sc,
    double &v1c,
    double &v2c)
{
    // Perdew-Wang 1991 correlation gradient term H = H_0 + H_1 (Phys. Rev. B 46, 6671 (1992), Eqs. (13)-(15)).
    constexpr double alpha_pw91 = 0.09;
    constexpr double cx = -0.001667;
    constexpr double cxc0 = 0.002568;
    constexpr double cc0 = -cx + cxc0;
    constexpr double nu = 15.7559203494831440; // (16 / pi) * (3 * pi^2)^(1/3)
    constexpr double beta_pw91 = nu * cc0;
    constexpr double gamma_eff = (beta_pw91 * beta_pw91) / (2.0 * alpha_pw91);

    constexpr double a1 = 0.023266;
    constexpr double a2 = 7.389e-6;
    constexpr double b1 = 8.723;
    constexpr double b2 = 0.472;
    constexpr double b3 = 1.0e4 * a2;

    constexpr double one_third = 1.0 / 3.0;
    const double rho_cbrt = std::pow(rho, one_third);
    const double rs = WIGNER_SEITZ_PREFACTOR / rho_cbrt;

    double ec = 0.0;
    double vc = 0.0;
    const int pw_flag = 0;
    XC_Functional::pw(rs, pw_flag, ec, vc);

    double h0 = 0.0;
    double dh0_term = 0.0;
    double v2_h0 = 0.0;
    eval_logarithmic_h0(rho, grho, rs, ec, vc, gamma_eff, beta_pw91, h0, dh0_term, v2_h0);

    // H_1(rs, t, s) = nu * (C_c(rs) - C_c(0) - (3/7) * C_x) * t^2 * exp(-100 * s^2).
    const double kf = KF_FROM_RS_PREFACTOR / rs;
    const double ks = KS_FROM_SQRT_KF_PREFACTOR * std::sqrt(kf);
    const double t2 = grho / (4.0 * ks * ks * rho * rho);
    const double s2 = (ks * ks / (kf * kf)) * t2;
    const double u_exp = -100.0 * s2;
    const double exp_u = std::exp(u_exp);

    const double rs2 = rs * rs;
    const double rs3 = rs2 * rs;
    const double p_rs = cxc0 + a1 * rs + a2 * rs2;
    const double q_rs = 1.0 + b1 * rs + b2 * rs2 + b3 * rs3;
    const double cc_rs = p_rs / q_rs - cx;

    const double rs_dp_drs = a1 * rs + 2.0 * a2 * rs2;
    const double rs_dq_drs = b1 * rs + 2.0 * b2 * rs2 + 3.0 * b3 * rs3;
    const double rs_dcc_drs = rs_dp_drs / q_rs - (p_rs * rs_dq_drs) / (q_rs * q_rs);

    const double k1_prefactor = nu * (cc_rs - cc0 - (3.0 / 7.0) * cx) * exp_u;
    const double h1 = k1_prefactor * t2;
    const double dh1_term = -(1.0 / 3.0) * (h1 * (7.0 + 8.0 * u_exp) + nu * t2 * exp_u * rs_dcc_drs);
    const double v2_h1 = (k1_prefactor * (1.0 + u_exp)) / (2.0 * ks * ks * rho);

    sc = rho * (h0 + h1);
    v1c = h0 + h1 + dh0_term + dh1_term;
    v2c = v2_h0 + v2_h1;
}

void XC_Functional::pbec(
    const double &rho,
    const double &grho,
    const int &iflag,
    double &sc,
    double &v1c,
    double &v2c)
{
    // Unpolarized PBE (iflag = 0) and PBEsol (iflag = 1) gradient correlation
    // (note: pbec_spin uses 1-based iflag = 1 for PBE and 2 for PBEsol):
    //   gamma = (1 - ln 2) / pi^2,  beta_PBE = 0.06672455060314922,  beta_PBEsol = 0.046.
    assert(iflag == 0 || iflag == 1);
    constexpr double gamma_pbe = 0.031090690869654895;
    constexpr double beta_pbe = 0.06672455060314922;
    constexpr double beta_pbesol = 0.046;

    constexpr double one_third = 1.0 / 3.0;
    const double rho_cbrt = std::pow(rho, one_third);
    const double rs = WIGNER_SEITZ_PREFACTOR / rho_cbrt;

    double ec = 0.0;
    double vc = 0.0;
    const int pw_flag = 0;
    XC_Functional::pw(rs, pw_flag, ec, vc);

    const double beta_val = (iflag == 0) ? beta_pbe : beta_pbesol;
    double h0 = 0.0;
    double dh0_term = 0.0;
    double v2_h0 = 0.0;
    eval_logarithmic_h0(rho, grho, rs, ec, vc, gamma_pbe, beta_val, h0, dh0_term, v2_h0);

    sc = rho * h0;
    v1c = h0 + dh0_term;
    v2c = v2_h0;
}

void XC_Functional::glyp(
    const double &rho,
    const double &grho,
    double &sc,
    double &v1c,
    double &v2c)
{
    // Closed-shell Miehlich-Savin-Stoll-Preuss form of LYP gradient correlation
    // (Chem. Phys. Lett. 157, 200 (1989), Eq. (2) specialized to rho_alpha = rho_beta = rho / 2):
    //   s_c = G(u) * grho,  where u = rho^(-1/3),
    //   G(u) = (a * b / 24) * u^5 * omega(u) * (1 + (7/3) * delta(u)),
    //   omega(u) = exp(-c * u) / (1 + d * u),  delta(u) = c * u + d * u / (1 + d * u).
    constexpr double a_lyp = 0.04918;
    constexpr double b_lyp = 0.132;
    constexpr double c_lyp = 0.2533;
    constexpr double d_lyp = 0.349;
    constexpr double prefactor = (a_lyp * b_lyp) / 24.0;

    const double u = 1.0 / std::cbrt(rho);
    const double u2 = u * u;
    const double u4 = u2 * u2;
    const double u5 = u4 * u;

    const double q = 1.0 + d_lyp * u;
    const double neg_c_u = -c_lyp * u;
    const double omega = std::exp(neg_c_u) / q;
    const double delta = c_lyp * u + (d_lyp * u) / q;
    const double l_factor = 1.0 + (7.0 / 3.0) * delta;

    const double g_coeff = prefactor * u5 * omega * l_factor;

    const double domega_du = -omega * (c_lyp + d_lyp / q);
    const double dl_du = (7.0 / 3.0) * (c_lyp + d_lyp / (q * q));
    const double dg_du = prefactor * u4 * (5.0 * omega * l_factor + u * domega_du * l_factor + u * omega * dl_du);
    const double du_drho = -u4 / 3.0;

    sc = g_coeff * grho;
    v1c = dg_du * du_drho * grho;
    v2c = 2.0 * g_coeff;
}

void XC_Functional::pbec_spin(
    double rho,
    double zeta,
    double grho,
    const int &iflag,
    double &sc,
    double &v1cup,
    double &v1cdw,
    double &v2c)
{
    xc_math::pbec_spin(rho, zeta, grho, iflag, sc, v1cup, v1cdw, v2c);
}
