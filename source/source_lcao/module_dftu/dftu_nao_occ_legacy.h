#ifndef DFTU_NAO_OCC_LEGACY_H
#define DFTU_NAO_OCC_LEGACY_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/hamilt.h"

#include <string>
#include <vector>

class Plus_U_Base;

namespace DFTU_LCAO {

/// @brief Legacy dft_plus_u=2 occupation update (not the onsite dft_plus_u=1 path).
///        Compute the occupation matrix
///        occ(m,m') = sum_R DMR(I,J,R) * <phi_0|chi_m(I)> * <chi_m'(J)|phi_R>
///        and delegate to the Plus_U member.
/// @param pv parallel-orbitals descriptor that owns BLACS context and
///        global<->local index maps; sourced by the caller from the same
///        Parallel_Orbitals used to build the Hamiltonian and density matrix.
/// @param mixing_dftu Enable legacy linear mixing after the first occupation is ready.
/// @param ks_solver KS solver name (e.g. "scalapack"); forwarded to the
///        multi-k path for folding-matrix selection.
template <typename T>
void cal_occ_mat_legacy(const Parallel_Orbitals* pv,
                        const UnitCell& ucell,
                        const std::vector<std::vector<T>>& dm,
                        const K_Vectors& kv,
                        const double& mixing_beta,
                        const bool mixing_dftu,
                        hamilt::Hamilt<T>* p_ham,
                        Plus_U_Base& dftu,
                        const bool gamma_only_local,
                        const int nspin,
                        const std::string& ks_solver);

} // namespace DFTU_LCAO

#endif
