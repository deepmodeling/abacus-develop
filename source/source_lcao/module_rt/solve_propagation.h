#ifndef TD_SOLVE_PROPAGATION_H
#define TD_SOLVE_PROPAGATION_H

#include <complex>

class Parallel_Blkcyclic; // Defined in source/source_base/parallel_blkcyc.h

namespace module_rt
{
#ifdef __MPI
/**
 * @brief Advance the wave functions by a direct Crank-Nicolson solve.
 * @param[in] matrix_layout Block-cyclic layout of the Hamiltonian and overlap.
 * @param[in] wfc_layout Block-cyclic layout of the wave functions.
 * @param[in] nband Number of bands.
 * @param[in] nlocal Number of orbitals.
 * @param[in] dt Time step in fs.
 * @param[in] Stmp Midpoint overlap.
 * @param[in] Htmp Midpoint Hamiltonian in Ry.
 * @param[in] P_k Moving-basis correction in Ry, or nullptr to use Htmp alone.
 * @param[in] psi_k_laststep Previous wave functions.
 * @param[out] psi_k Updated wave functions.
 */
void solve_propagation(const Parallel_Blkcyclic& matrix_layout,
                       const Parallel_Blkcyclic& wfc_layout,
                       const int nband,
                       const int nlocal,
                       const double dt,
                       const std::complex<double>* Stmp,
                       const std::complex<double>* Htmp,
                       const std::complex<double>* P_k,
                       const std::complex<double>* psi_k_laststep,
                       std::complex<double>* psi_k);
#endif
} // namespace module_rt

#endif // TD_SOLVE_PROPAGATION_H
