// Generalized-gradient approximation (GGA) exchange functionals in Hartree atomic units:
//   - Becke88 (spin-unpolarized and single-spin-channel): A. D. Becke, Phys. Rev. A 38, 3098 (1988)
//   - PW91 exchange (ggax): J. P. Perdew et al., Phys. Rev. B 46, 6671 (1992)
//   - PBE / revPBE / PBEsol exchange (pbex): delegated to xc_math::pbex
//   - OPTX total exchange (optx): N. C. Handy and A. J. Cohen, Mol. Phys. 99, 403 (2001)
//   - Wu-Cohen exchange (wcx): Z. Wu and R. E. Cohen, Phys. Rev. B 73, 235116 (2006)

#include "xc_functional.h"
#include "xc_math.h"

#include "source_base/constants.h"

#include <algorithm>
#include <cmath>

namespace
{

// Fermi wavevector prefactor (3 * pi^2)^(1/3).
constexpr double FERMI_WAVEVECTOR_PREFACTOR = 3.0936677262801359;

// Single-spin-channel Becke88 gradient correction:
//   B_sigma(rho_s, gamma_s) = -beta * rho_s^(4/3) * x^2 / (1 + 6 * beta * x * asinh(x)),
//   where gamma_s = |grad rho_s|^2 and x = sqrt(gamma_s) / rho_s^(4/3).
// Outputs:
//   sx  = B_sigma
//   v1x = d(B_sigma) / d(rho_s)
//   v2x = 2 * d(B_sigma) / d(gamma_s)
void becke88_channel(
    const double rho_s,
    const double gamma_s,
    double &sx,
    double &v1x,
    double &v2x)
{
    constexpr double beta = 0.0042;
    const double rho_cbrt = std::cbrt(rho_s);
    const double rho_43 = rho_s * rho_cbrt;
    const double grad_norm = std::sqrt(gamma_s);
    const double x = grad_norm / rho_43;
    const double x2 = x * x;

    const double one_plus_x2 = 1.0 + x2;
    const double hypot_x = std::sqrt(one_plus_x2);
    const double asinh_x = std::asinh(x);
    const double denom = 1.0 + 6.0 * beta * x * asinh_x;
    const double denom_sq = denom * denom;

    // 1 - 6 * beta * x^2 / sqrt(1 + x^2) = D(x) - x * D'(x).
    const double d_minus_xdprime = 1.0 - 6.0 * beta * x2 / hypot_x;

    sx = -beta * gamma_s / (rho_43 * denom);
    v1x = (4.0 / 3.0) * beta * rho_cbrt * (x2 / denom_sq) * d_minus_xdprime;
    v2x = -beta * (denom + d_minus_xdprime) / (rho_43 * denom_sq);
}

} // namespace

void XC_Functional::becke88(
    const double &rho,
    const double &grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    // Exact spin-scaling for closed-shell density: rho_sigma = rho / 2, |grad rho_sigma|^2 = grho / 4.
    const double rho_half = 0.5 * rho;
    const double gamma_quarter = 0.25 * grho;
    double sx_chan = 0.0;
    double v1x_chan = 0.0;
    double v2x_chan = 0.0;
    becke88_channel(rho_half, gamma_quarter, sx_chan, v1x_chan, v2x_chan);

    sx = 2.0 * sx_chan;
    v1x = v1x_chan;
    v2x = 0.5 * v2x_chan;
}

void XC_Functional::becke88_spin(
    double rho,
    double grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    becke88_channel(rho, grho, sx, v1x, v2x);
}

void XC_Functional::ggax(
    const double &rho,
    const double &grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    // Perdew-Wang 1991 exchange gradient enhancement (Phys. Rev. B 46, 6671 (1992), Eq. (8)):
    //   F_x(s) - 1 = s^2 * (a3 - a4 * exp(-d * s^2) - b1 * s^2) / (1 + a1 * s * asinh(a2 * s) + b1 * s^4).
    constexpr double a1 = 0.19645;
    constexpr double a2 = 7.7956;
    constexpr double a3 = 0.2743;
    constexpr double a4 = 0.1508;
    constexpr double b1 = 0.004;
    constexpr double exp_decay = 100.0;

    const double rho_cbrt = std::cbrt(rho);
    const double kf = FERMI_WAVEVECTOR_PREFACTOR * rho_cbrt;
    const double ex_unif = -0.75 * kf / ModuleBase::PI;

    const double four_kf2_rho2 = 4.0 * kf * kf * rho * rho;
    const double p = grho / four_kf2_rho2;
    const double s = std::sqrt(p);

    const double exp_arg = -exp_decay * p;
    const double exp_term = a4 * std::exp(exp_arg);
    const double r_val = a3 - exp_term - b1 * p;
    const double numer = p * r_val;
    const double dnumer_dp = r_val + p * (exp_decay * exp_term - b1);

    const double a2_s = a2 * s;
    const double asinh_a2_s = std::asinh(a2_s);
    const double one_plus_a2_s_sq = 1.0 + a2_s * a2_s;
    const double hypot_a2_s = std::sqrt(one_plus_a2_s_sq);
    const double denom = 1.0 + a1 * s * asinh_a2_s + b1 * p * p;

    const double asinh_over_s = (s > 1.0e-12) ? (asinh_a2_s / s) : a2;
    const double ddenom_dp = 0.5 * a1 * (asinh_over_s + a2 / hypot_a2_s) + 2.0 * b1 * p;

    const double delta_fx = numer / denom;
    const double d_delta_fx_dp = (dnumer_dp * denom - numer * ddenom_dp) / (denom * denom);

    sx = rho * ex_unif * delta_fx;
    v1x = ex_unif * ((4.0 / 3.0) * delta_fx - (8.0 / 3.0) * p * d_delta_fx_dp);
    v2x = (ex_unif / (2.0 * kf * kf * rho)) * d_delta_fx_dp;
}

void XC_Functional::pbex(
    const double &rho,
    const double &grho,
    const int &iflag,
    double &sx,
    double &v1x,
    double &v2x)
{
    xc_math::pbex(rho, grho, iflag, sx, v1x, v2x);
}

void XC_Functional::optx(
    const double rho,
    const double grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    // Handy-Cohen OPTX exchange (Mol. Phys. 99, 403 (2001), Eq. (10)).
    // Note: OPTX returns the full exchange energy density (scaled Dirac + gradient term),
    // because XC_Functional::xc sets the homogeneous term to zero when OPTX is active.
    constexpr double rho_cutoff = 1.0e-30;
    constexpr double grad_sq_floor = 1.0e-10;
    constexpr double two_cbrt = 1.2599210498948732;
    constexpr double two_53 = 3.1748021039363990;
    constexpr double gamma_optx = 0.006;
    constexpr double a1_cx = 0.97845711702844210; // 1.05151 * (3/4) * (6/pi)^(1/3)
    constexpr double a2 = 1.43169;

    if (rho <= rho_cutoff)
    {
        sx = 0.0;
        v1x = 0.0;
        v2x = 0.0;
        return;
    }

    const double sigma_eff = std::max(grho, grad_sq_floor);
    const double rho_cbrt = std::cbrt(rho);
    const double rho_43 = rho * rho_cbrt;
    const double grad_eff = std::sqrt(sigma_eff);
    const double x_sigma = two_cbrt * grad_eff / rho_43;
    const double w = gamma_optx * x_sigma * x_sigma;
    const double inv_one_plus_w = 1.0 / (1.0 + w);
    const double u = w * inv_one_plus_w;
    const double a2_u2 = a2 * u * u;
    const double deriv_factor = rho_43 * a2_u2 * inv_one_plus_w;

    sx = -rho_43 * (a1_cx + a2_u2) / two_cbrt;
    v1x = (4.0 / 3.0) * (sx + two_53 * deriv_factor) / rho;
    v2x = -two_53 * deriv_factor / sigma_eff;
}

void XC_Functional::wcx(
    const double &rho,
    const double &grho,
    double &sx,
    double &v1x,
    double &v2x)
{
    // Wu-Cohen exchange gradient enhancement (Phys. Rev. B 73, 235116 (2006), Eqs. (2)-(5)):
    //   F_x(s) - 1 = x(p) / (1 + x(p) / kappa),   p = s^2,
    //   x(p) = (10/81) * p + (mu - 10/81) * p * exp(-p) + ln(1 + c * p^2).
    constexpr double kappa = 0.804;
    constexpr double mu = 0.2195149727645171;
    constexpr double mu_ge = 10.0 / 81.0;
    constexpr double c_wc = 0.00793746933516;

    const double rho_cbrt = std::cbrt(rho);
    const double kf = FERMI_WAVEVECTOR_PREFACTOR * rho_cbrt;
    const double ex_unif = -0.75 * kf / ModuleBase::PI;

    const double p = grho / (4.0 * kf * kf * rho * rho);
    const double neg_p = -p;
    const double exp_minus_p = std::exp(neg_p);
    const double one_plus_cp2 = 1.0 + c_wc * p * p;

    const double x_val = mu_ge * p + (mu - mu_ge) * p * exp_minus_p + std::log(one_plus_cp2);
    const double dx_dp = mu_ge + (mu - mu_ge) * (1.0 - p) * exp_minus_p + (2.0 * c_wc * p) / one_plus_cp2;

    const double denom = 1.0 + x_val / kappa;
    const double delta_fx = x_val / denom;
    const double d_delta_fx_dp = dx_dp / (denom * denom);

    sx = rho * ex_unif * delta_fx;
    v1x = ex_unif * ((4.0 / 3.0) * delta_fx - (8.0 / 3.0) * p * d_delta_fx_dp);
    v2x = (ex_unif / (2.0 * kf * kf * rho)) * d_delta_fx_dp;
}
