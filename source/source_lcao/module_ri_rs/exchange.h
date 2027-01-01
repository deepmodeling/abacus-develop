#ifndef ABACUS_RIRS_EXCHANGE_H
#define ABACUS_RIRS_EXCHANGE_H

#include "source_base/matrix.h"
#include "source_base/parallel_blkcyc.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"
#include <memory>
#include <vector>

namespace rirs
{
enum class ExxStep { Converged, Limit, Repeat };

/// Cycle zero is the semilocal preconvergence, with no hybrid density yet.
inline ExxStep outer_step(int cycle, int limit, bool separate, int iter, double delta_ev, double scf_thr_ev)
{
    if (cycle == 0) return ExxStep::Repeat;
    if (!separate) return ExxStep::Converged;
    if (iter == 1) return ExxStep::Converged;
    if (delta_ev < scf_thr_ev) return ExxStep::Converged;
    return cycle >= limit ? ExxStep::Limit : ExxStep::Repeat;
}

/// One screened exchange operator and its fixed interpolation for an SCF calculation.
template<class T>
class Exchange
{
  public:
    using KSpinDM = std::vector<std::vector<T>>;
    /// Set up the periodic AO distribution and atomic interpolation points.
    Exchange(const UnitCell& cell, const K_Vectors& kv, const LCAO_Orbitals& orbitals,
             const Parallel_Blkcyclic& distribution, const Input_para& input);
    ~Exchange();
    /// Update the hybrid operator at every inner step of a non-separated loop.
    void iter_init(const KSpinDM& dmk);
    /// Advance exchange only when another inner SCF is required.
    ExxStep next_exx_cycle(const KSpinDM& dmk, int iter, double energy, double scf_thr_ev);
    /// Number of exchange loops started after the semilocal stage.
    int step() const { return exx_cycle; }
    /// Exchange energy in Ry, including the functional coefficient.
    double energy() const { return exx_energy_ry; }
    /// Add the rank-local part of the Fock operator in column-major storage.
    void add_hk(int ik, T* hk) const;
    /// Evaluate both derivatives from the last density and the retained fit.
    void exx_derivatives(ModuleBase::matrix& force, ModuleBase::matrix& stress);

  private:
    struct ExxState;
    std::unique_ptr<ExxState> state;
    int exx_cycle = 0;
    double prev_etot_ry = 0.;
    double exx_energy_ry = 0.;
    void compute_exx(const KSpinDM& dmk);
};
}
#endif
