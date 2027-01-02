#ifndef LIBXC_TB09_H
#define LIBXC_TB09_H

#ifdef __LIBXC
#include "source_base/vector3.h"

#include <array>
#include <vector>

namespace XC_Functional_Libxc
{
double tb09_gradient_ratio(double total_density, double gradient_squared);

// Sum |grad(n_up + n_down)| / (n_up + n_down) on this rank's grid.
double tb09_gradient_sum(int nspin, const std::vector<double> &rho, const std::vector<double> &sigma);

// Apply the original Tran-Blaha coefficients to the whole-cell average (bohr^-1).
double tb09_c_from_gradient(double average_gradient);

// Enforce the von Weizsaecker lower bound when the density and kinetic density
// come from independently pseudized or mixed fields. Atomic units, Libxc tau.
double tb09_kinetic_density(double density, double gradient_squared, double tau);

// Convert ABACUS kinetic densities to Libxc tau, with an optional closed-shell core.
// Rows of kin_r are spin components. The result interleaves them at each grid point.
std::vector<double> tb09_tau_grid(int nspin, int nrxx, const double *const *kin_r, const std::vector<double> &core_tau);

// Local TB09 exchange + PW92 LDA correlation in Libxc's grid layout.
// nspin is 1 (total density) or 2 (collinear up/down densities).
// Grid points interleave the two spin components, and polarized sigma contains
// the up/up, up/down, and down/down gradient products, in that order.
// tau is one half the occupied orbital gradient norm squared summed at each point.
// The caller supplies the dimensionless c. The returned potential is in Ry.
std::vector<double> v_xc_tb09(
    int nspin,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    const std::vector<double> &lapl,
    const std::vector<double> &tau,
    double c);

struct Tb09SpinChannels
{
    std::vector<double> rho;
    std::vector<double> sigma;
    std::vector<double> lapl;
    std::vector<double> tau;
    std::vector<std::array<double, 3>> direction;
};

// Rho, lapl, and tau interleave the Pauli components (0, x, y, z).
// Gradient components each contain the same real-space grid.
Tb09SpinChannels make_tb09_spin_channels(
    const std::vector<double> &rho,
    const std::vector<std::vector<ModuleBase::Vector3<double>>> &gradient,
    const std::vector<double> &lapl,
    const std::vector<double> &tau);

std::array<double, 4> tb09_pauli_potential(double v_up, double v_down, const std::array<double, 3> &direction);
} // namespace XC_Functional_Libxc
#endif

#endif
