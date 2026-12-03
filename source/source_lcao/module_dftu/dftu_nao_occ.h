#ifndef DFTU_LCAO_OCC_H
#define DFTU_LCAO_OCC_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/matrix.h"
#include "source_estate/occ_matrix.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/hamilt.h"

#include <complex>
#include <map>
#include <stdexcept>
#include <utility>
#include <string>
#include <vector>

class Plus_U_Base;
class OccupationMatrix;

namespace DFTU_LCAO {

/// Linear mixing state for onsite LCAO dft_plus_u=1, owned by the LCAO solver.
/// Kept separate from PW flat buffers and alive across Hamiltonian/ionic rebuilds.
/// Inline because this small state needs no legacy projector kernels from dftu_nao_occ.cpp.
class OnsiteOccupationMixer
{
  public:
    explicit OnsiteOccupationMixer(const double beta) : beta_(beta) {}

    void seed_save(const UnitCell& cell, const std::vector<int>& channels,
                   const OccupationMatrix& occupation)
    {
        const int spins = occupation.nspin() == 2 ? 2 : 1;
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            const int l = channels.at(cell.iat2it[atom]);
            if (l < 0) { continue; }
            for (int spin = 0; spin < spins; ++spin)
            {
                const ModuleBase::matrix& matrix = occupation.mat(atom, l, spin);
                previous_[std::make_pair(atom, spin)].assign(matrix.c, matrix.c + matrix.nr * matrix.nc);
            }
        }
    }

    void update_occupation(OccupationMatrix& occupation, const int atom, const int l,
                           const int spin, std::vector<double>& output)
    {
        const std::pair<int, int> key = std::make_pair(atom, spin);
        std::map<std::pair<int, int>, std::vector<double>>::iterator previous = previous_.find(key);
        if (previous != previous_.end())
        {
            if (previous->second.size() != output.size())
            {
                throw std::invalid_argument("LCAO occupation mixing block size changed");
            }
            for (std::size_t i = 0; i < output.size(); ++i)
            {
                output[i] = beta_ * output[i] + (1.0 - beta_) * previous->second[i];
            }
        }
        // No previous block: the first unseeded projection passes through.
        previous_[key] = output;
        occupation.set_flat(atom, l, spin, output);
    }

  private:
    const double beta_;
    std::map<std::pair<int, int>, std::vector<double>> previous_;
};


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
void cal_occ_mat(const Parallel_Orbitals* pv,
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

// calculate the local occupation number matrix (k-point version)
//
// @note Hard to unit-test: requires a full wavefunction (Psi), two-center
// integrator, and PSI-to-2D distribution (p2s_dist) to build srho.
// Consider extracting the srho computation into an injectable interface
// if unit-test coverage is needed.
void cal_occ_mat_k(const Parallel_Orbitals* pv,
                   const UnitCell& ucell,
                   const std::vector<std::vector<std::complex<double>>>& dm_k,
                   const K_Vectors& kv,
                   const double& mixing_beta,
                   const bool mixing_dftu,
                   hamilt::Hamilt<std::complex<double>>* p_ham,
                   const bool gamma_only_local,
                   Plus_U_Base& dftu,
                   const std::string& ks_solver);

// calculate the local occupation number matrix (gamma-point version)
//
// @note Hard to unit-test: requires a full wavefunction (Psi) and
// two-center integrator to build srho. Consider extracting the srho
// computation into an injectable interface if unit-test coverage is needed.
void cal_occ_mat_gamma(const Parallel_Orbitals* pv,
                       const UnitCell& ucell,
                       const std::vector<std::vector<double>>& dm_gamma,
                       const double& mixing_beta,
                       const bool mixing_dftu,
                       hamilt::Hamilt<double>* p_ham,
                       Plus_U_Base& dftu);

} // namespace DFTU_LCAO

#endif
