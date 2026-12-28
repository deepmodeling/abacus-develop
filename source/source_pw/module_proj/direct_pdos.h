#ifndef DIRECT_PDOS_H
#define DIRECT_PDOS_H

#include <complex>
#include <vector>

namespace projectors
{
/// W(mu,n) = |<phi_mu|psi_n>|^2 / <phi_mu|phi_mu> in the finite PW basis.
/// Phi is column-major (npw,norbitals); Psi has column stride >= npw.
/// Sum G-distributed amplitudes and norms within the pool before squaring.
/// Returns column-major weights (norbitals,nbands), replicated in the pool.
/// Nonorthogonal orbitals may double count; no interorbital overlap is built.
std::vector<double> direct_pdos(const std::vector<std::complex<double>>& phi,
                                const std::complex<double>* wavefunctions,
                                int npw, int norbitals, int nbands, int stride);
} // namespace projectors
#endif
