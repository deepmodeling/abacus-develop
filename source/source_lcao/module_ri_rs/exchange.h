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
/// One screened exchange operator and its fixed interpolation for an SCF calculation.
template<class T>
class Exchange
{
  public:
    using Density = std::vector<std::vector<T>>;
    /// Set up the periodic AO distribution and atomic interpolation points.
    Exchange(const UnitCell& cell, const K_Vectors& kv, const LCAO_Orbitals& orbitals,
             const Parallel_Blkcyclic& distribution, const Input_para& input);
    ~Exchange();
    /// Update the hybrid operator at every inner step of a non-separated loop.
    void iter_init(const Density& density);
    /// After inner SCF convergence, return true if the hybrid cycle is finished.
    /// Otherwise activate hybrid XC on the first call, refresh EXX for a separate loop
    /// and start the next outer iteration.
    bool advance_exx_loop(const Density& density, int iter, double energy, double threshold);
    /// Number of exchange loops started after the semilocal stage.
    int step() const { return outer; }
    /// Exchange energy in Ry, including the functional coefficient.
    double energy() const { return exchange_energy; }
    /// Add the rank-local part of the Fock operator in column-major storage.
    void add_hk(int ik, T* hk) const;
    /// Evaluate both derivatives from the last density and the retained fit.
    void compute_force_stress(ModuleBase::matrix& force, ModuleBase::matrix& stress);

  private:
    struct Model;
    std::unique_ptr<Model> model;
    int outer = 0;
    double previous_energy = 0.;
    double exchange_energy = 0.;
    void compute_exx(const Density& density);
};
}
#endif
