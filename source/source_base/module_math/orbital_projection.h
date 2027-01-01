#ifndef ORBITAL_PROJECTION_H
#define ORBITAL_PROJECTION_H

#include <complex>
#include <vector>

namespace ModuleBase
{
enum class PdosMethod { None, Direct, Mulliken, Lowdin };

/// Hermitian positive-definite matrix power, column-major storage.
/// Löwdin uses power -1/2 on overlaps B, or +1/2 on LCAO coefficients C.
/// Reject numerically dependent orbitals rather than silently changing the basis.
std::vector<std::complex<double>> overlap_power(
    const std::vector<std::complex<double>>& overlap, int size, double power);

/// overlap is B for Direct/Mulliken, or the orthogonalized amplitude for Löwdin.
/// coefficient is the expansion in the original orbitals (Mulliken only).
double orbital_projection_weight(std::complex<double> overlap,
                                 std::complex<double> coefficient,
                                 double norm, PdosMethod method);
}
#endif
