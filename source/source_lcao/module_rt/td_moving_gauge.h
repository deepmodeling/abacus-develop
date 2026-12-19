#ifndef TD_MOVING_GAUGE_H
#define TD_MOVING_GAUGE_H

#include "source_base/basis_flattened_indexing.h"
#include "source_base/matrix.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/vector3.h"
#include "source_cell/unitcell.h"
#include "td_overlap_derivatives.h"

#include <array>
#include <complex>
#include <map>
#include <vector>

namespace module_rt
{

class TD_MovingGauge
{
  public:
    explicit TD_MovingGauge(const TD_OverlapDerivatives &derivatives) : derivatives_(derivatives) {}

    /// Borrow the same endpoint and translation phases as the hybrid Hamiltonian.
    struct HybridPhase
    {
        const ModuleBase::Vector3<double> &a;
        const std::map<ModuleBase::Vector3<int>, std::complex<double>> &values;
    };

    /// Refresh the column ownership map. Return the optional C-force output
    /// for the shared integral pass, releasing any previous contractions.
    TD_OverlapDerivatives::Components *prepare(const BasisFlattenedIndexing &basis,
                                               const Parallel_Blkcyclic &layout,
                                               bool need_force);

    /**
     * @brief Accumulate the moving spatial gauge correction in P_k.
     * Uses UnitCell velocities in Hartree atomic units and returns the correction
     * in Rydberg units through P_k, including the factor of two in the conversion.
     */
    void get_P_k(
        const UnitCell *ucell,
        const ModuleBase::Vector3<double> &kvec_d,
        std::complex<double> *P_k,
        std::size_t matrix_size,
        int hk_ld,
        const HybridPhase *hybrid) const;

    /// Add this rank's BB and C contributions at one k point, in Ry/bohr.
    /// Use the same hybrid phase as the supplied overlap, or nullptr for ordinary folding.
    void add_force_k(
        const UnitCell &ucell,
        const ModuleBase::Vector3<double> &kvec_d,
        const Parallel_Blkcyclic &layout,
        const std::complex<double> *overlap,
        const std::complex<double> *dmk,
        const HybridPhase *hybrid,
        ModuleBase::matrix &force) const;

  private:
    using FoldedGradients = std::array<std::vector<std::complex<double>>, 3>;
    void fold_connection(const UnitCell &ucell,
                         const ModuleBase::Vector3<double> &kvec_d,
                         const HybridPhase *hybrid,
                         std::size_t size,
                         int ld,
                         FoldedGradients &gradients,
                         std::complex<double> *P_k) const;

    // Each column belongs to one ket atom, including all its periodic images.
    std::vector<int> column_atom_;
    const TD_OverlapDerivatives &derivatives_;
    // The bra velocity contracts the Hessian. Only allocated for forces.
    TD_OverlapDerivatives::Components cr_;
};

} // namespace module_rt

#endif // TD_MOVING_GAUGE_H
