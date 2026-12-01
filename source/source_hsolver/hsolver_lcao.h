#ifndef HSOLVERLCAO_H
#define HSOLVERLCAO_H

#include "source_estate/elecstate.h"
#include "source_hsolver/hs_matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include "source_estate/module_charge/charge.h"
#include "source_estate/module_dm/density_matrix.h" // mohan add 20251103
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <vector>

namespace ModuleBase
{
class DdlaContext;
}

namespace hsolver
{

template <typename T>
class DdlaResidency;

template <typename TK>
class HSolverLCAO
{
  public:
    using DmToRho = void (*)(std::vector<hamilt::HContainer<double>*>&, int, Charge*, double, double, bool);

    HSolverLCAO(const Parallel_Orbitals* ParaV_in,
                const std::string method_in,
                const int kpar_lcao_in,
                const int nlocal_in,
                const int nbands_in,
                const double nelec_in,
                const bool use_gpu_in,
                const int world_nproc_in,
                const int world_rank_in,
                const double overlap_cutoff_in,
                ModuleBase::DdlaContext* ddla_context_in,
                DdlaResidency<TK>* ddla_resident_in = nullptr)
        : ParaV(ParaV_in), method(method_in), kpar_lcao(kpar_lcao_in), nlocal(nlocal_in), nbands(nbands_in),
          nelec(nelec_in), use_gpu(use_gpu_in), world_nproc(world_nproc_in), world_rank(world_rank_in),
          overlap_cutoff(overlap_cutoff_in), ddla_context(ddla_context_in), ddla_resident(ddla_resident_in){};

    /// @param hs supplies H(k) and S(k) of the Hamiltonian for each k point
    /// Ordinary solvers update DMK/DMR and construct density unless skip_charge is set.
    /// @param dm2rho required density builder supplied by the caller; never stored.
    /// PEXSI constructs the density here while its DM/EDM buffers are alive.
    void solve(HSMatrix<TK>& hs,
               psi::Psi<TK>& psi,
               elecstate::ElecState* pes,
               module_dm::DensityMatrix<TK, double>& dm,
               Charge& chr,
               const int nspin,
               const double omega, // current cell volume (ucell.omega)
               const bool skip_charge,
               DmToRho dm2rho);

  private:
    /// @param ddla LibDDLA handle on the grid of hk and sk; used by ks_solver ddla, nullptr otherwise
    /// @param ik k point of hk and sk
    /// @param resident matrices of ks_solver ddla kept on the handle ddla, or nullptr
    void hamiltSolvePsiK(ModuleBase::MatrixBlock<TK>& hk,
                         ModuleBase::MatrixBlock<TK>& sk,
                         psi::Psi<TK>& psi,
                         double* eigenvalue,
                         int kpoint,
                         const Parallel_Blkcyclic* pool,
                         const ModuleBase::DdlaContext* ddla,
                         DdlaResidency<TK>* resident);

    void parakSolve(HSMatrix<TK>& hs,
                    psi::Psi<TK>& psi,
                    elecstate::ElecState* pes,
                    const int kpar,
                    const int nspin); // for kpar_lcao > 1

    // The solving algorithm using cusolver is different from others, so a separate function is needed
    void parakSolve_cusolver(HSMatrix<TK>& hs,
                             psi::Psi<TK>& psi,
                             elecstate::ElecState* pes);

    const Parallel_Orbitals* ParaV = nullptr;

    const std::string method;

    const int kpar_lcao; // number of pools for LCAO diagonalization
    const int nlocal;    // global dimension of the NAO Hamiltonian
    const int nbands;    // number of bands to be solved for
    const double nelec;  // total number of electrons for density normalization and PEXSI
    const bool use_gpu;  // true if running on GPU, only used by the native-ELPA branch
    const int world_nproc;
    const int world_rank;
    const double overlap_cutoff;

    /// LibDDLA handle owned by the caller for ks_solver ddla, kept across solves
    /// on the grid of ParaV; nullptr makes each solve bind a handle of its own.
    ModuleBase::DdlaContext* const ddla_context;

    /// Factors of S(k) and eigenvectors kept in the memory of ddla_context
    /// between solves (ks_solver ddla with kpar 1), owned by the caller with
    /// the handle; nullptr solves without keeping them.
    DdlaResidency<TK>* const ddla_resident;
};

} // namespace hsolver

#endif
