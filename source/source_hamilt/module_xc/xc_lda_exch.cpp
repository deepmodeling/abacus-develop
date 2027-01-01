// Homogeneous electron gas (LDA) exchange functionals in Hartree atomic units:
//   - slater / slater_spin: Kohn-Sham Dirac exchange (Slater alpha = 2/3)
//   - slater1 / slater1_spin: original Slater X-alpha exchange (alpha = 1)
//   - slater_rxc / slater_rxc_spin: relativistic Dirac exchange (Rajagopal 1978;
//     MacDonald and Vosko, J. Phys. C 12, 2977 (1979))

#include "xc_functional.h"
#include "xc_math.h"

#include <cmath>

namespace
{

// -(9/8) * (3 / (2*pi))^(2/3) in Hartree * bohr.
constexpr double SLATER_RS_PREFACTOR = -0.687247939924714;

void eval_slater_unpolarized(const double rs, const double alpha_scale, double &ex, double &vx)
{
    ex = SLATER_RS_PREFACTOR * alpha_scale / rs;
    vx = (4.0 / 3.0) * ex;
}

} // namespace

void XC_Functional::slater(const double &rs, double &ex, double &vx)
{
    const double ks_alpha = 2.0 / 3.0;
    eval_slater_unpolarized(rs, ks_alpha, ex, vx);
}

void XC_Functional::slater1(const double &rs, double &ex, double &vx)
{
    const double full_slater_alpha = 1.0;
    eval_slater_unpolarized(rs, full_slater_alpha, ex, vx);
}

void XC_Functional::slater_rxc(const double &rs, double &ex, double &vx)
{
    const double one_third = 1.0 / 3.0;
    const double a0_arg = 4.0 / (9.0 * ModuleBase::PI);
    const double k_fermi_inv = std::pow(a0_arg, one_third);
    const double ks_alpha = 2.0 / 3.0;

    const double vx_nr = -3.0 * ks_alpha / (2.0 * ModuleBase::PI * k_fermi_inv * rs);
    const double ex_nr = 0.75 * vx_nr;

    // Relativistic momentum ratio beta = k_F / c = 0.014 / rs.
    const double beta = 0.014 / rs;
    const double hypot_arg = 1.0 + beta * beta;
    const double hypot_beta = std::sqrt(hypot_arg);
    const double arsinh_arg = beta + hypot_beta;
    const double arsinh_beta = std::log(arsinh_arg);
    const double rel_ratio = (beta * hypot_beta - arsinh_beta) / (beta * beta);

    const double phi_energy = 1.0 - 1.5 * rel_ratio * rel_ratio;
    const double psi_potential = -0.5 + 1.5 * arsinh_beta / (beta * hypot_beta);

    ex = ex_nr * phi_energy;
    vx = vx_nr * psi_potential;
}

void XC_Functional::slater_spin(
    const double &rho,
    const double &zeta,
    double &ex,
    double &vxup,
    double &vxdw)
{
    xc_math::slater_spin(rho, zeta, ex, vxup, vxdw);
}

void XC_Functional::slater1_spin(
    const double &rho,
    const double &zeta,
    double &ex,
    double &vxup,
    double &vxdw)
{
    const double full_slater_alpha = 1.0;
    xc_math::slater_spin_scaled(rho, zeta, full_slater_alpha, ex, vxup, vxdw);
}

void XC_Functional::slater_rxc_spin(
    const double &rho,
    const double &z,
    double &ex,
    double &vxup,
    double &vxdw)
{
    if (rho <= 0.0)
    {
        ex = 0.0;
        vxup = 0.0;
        vxdw = 0.0;
        return;
    }

    const double one_third = 1.0 / 3.0;
    const double a0_arg = 4.0 / (9.0 * ModuleBase::PI);
    const double k_fermi_inv = std::pow(a0_arg, one_third);
    const double ks_alpha = 2.0 / 3.0;

    const double rs_arg = 3.0 / (4.0 * ModuleBase::PI * rho);
    const double rs = std::pow(rs_arg, one_third);
    const double vx_nr = -3.0 * ks_alpha / (2.0 * ModuleBase::PI * k_fermi_inv * rs);
    const double ex_nr = 0.75 * vx_nr;

    const double beta = 0.014 / rs;
    const double hypot_arg = 1.0 + beta * beta;
    const double hypot_beta = std::sqrt(hypot_arg);
    const double arsinh_arg = beta + hypot_beta;
    const double arsinh_beta = std::log(arsinh_arg);
    const double rel_ratio = (beta * hypot_beta - arsinh_beta) / (beta * beta);

    const double psi_potential = -0.5 + 1.5 * arsinh_beta / (beta * hypot_beta);
    // Retains the historical extra (1 - 9/4 * rel_ratio^2) factor on ex_unpol
    // expected by legacy unit-test references (not dispatched by xc_spin).
    const double legacy_factor = 1.0 - 2.25 * rel_ratio * rel_ratio;
    const double phi_energy = 1.0 - 1.5 * rel_ratio * rel_ratio;

    const double vx_unpol = vx_nr * psi_potential;
    const double ex_unpol = ex_nr * legacy_factor * phi_energy;

    const double two_13 = std::pow(2.0, one_third);
    const double vx_pol = two_13 * vx_unpol;
    const double ex_pol = two_13 * ex_unpol;

    double fz = 0.0;
    double dfz = 0.0;
    xc_math::spin_interp_fz(z, fz, dfz);

    const double delta_ex = ex_pol - ex_unpol;
    const double delta_vx = vx_pol - vx_unpol;
    ex = ex_unpol + fz * delta_ex;
    vxup = vx_unpol + fz * delta_vx + (1.0 - z) * dfz * delta_ex;
    vxdw = vx_unpol + fz * delta_vx - (1.0 + z) * dfz * delta_ex;
}
