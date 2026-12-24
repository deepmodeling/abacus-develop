#ifndef LOWDIN_PDOS_H
#define LOWDIN_PDOS_H

#include <complex>
#include <vector>

namespace projectors
{
struct LowdinPdos
{
    int rank = 0;
    double smallest_eigenvalue = 0.0;
    double largest_eigenvalue = 0.0;
    // Column major: orbital + band * norbitals.
    std::vector<double> weights;
};

/// S = Phi^dagger Phi and B = Phi^dagger Psi, both column major.
/// Normalize each atomic orbital in the finite PW metric, then use the
/// symmetric inverse square root, dropping eigenvalues <= rtol * lambda_max.
/// The sum of weights is the norm in the retained atomic subspace; it is
/// deliberately not rescaled to one.
LowdinPdos lowdin_pdos(std::vector<std::complex<double>> overlap,
                      std::vector<std::complex<double>> projections,
                      int norbitals,
                      int nbands,
                      double rtol);
} // namespace projectors
#endif
