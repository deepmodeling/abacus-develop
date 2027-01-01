#ifndef PROJECT_PDOS_H
#define PROJECT_PDOS_H

#include "source_base/module_math/orbital_projection.h"
#include <complex>
#include <vector>

namespace projectors
{
/// Project G-distributed PW states; reduce B and (for Mulliken/Löwdin) S
/// within the pool before transforming amplitudes. Direct only needs diag(S).
/// Phi is column-major (npw,norbitals); Psi has column stride >= npw.
/// Returns column-major weights (norbitals,nbands), replicated in the pool.
std::vector<double> project_pdos(const std::vector<std::complex<double>>& phi,
                                const std::complex<double>* wavefunctions,
                                int npw, int norbitals, int nbands, int stride,
                                ModuleBase::PdosMethod method);
} // namespace projectors
#endif
