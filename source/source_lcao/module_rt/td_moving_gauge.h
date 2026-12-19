#ifndef TD_MOVING_GAUGE_H
#define TD_MOVING_GAUGE_H

#include "source_base/basis_flattened_indexing.h"
#include "source_base/matrix.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/vector3.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "td_overlap_derivatives.h"

#include <array>
#include <complex>
#include <map>
#include <memory>
#include <vector>

namespace module_rt
{

class TD_MovingGauge
{
  public:
    TD_MovingGauge() = default;
    ~TD_MovingGauge() = default;

    /// Borrow the same endpoint and translation phases as the hybrid Hamiltonian.
    struct HybridPhase
    {
        const ModuleBase::Vector3<double> &a;
        const std::map<ModuleBase::Vector3<int>, std::complex<double>> &values;
    };

    /**
     * @brief Rebuild the R-space overlap derivatives for the current geometry.
     * Replaces all atom pairs and periodic images with those in sR_template,
     * then evaluates derivatives with respect to the ket atom's Cartesian position.
     * Request Hessian contractions only when computing forces.
     */
    template <typename T_sR>
    void init_DR(
        const hamilt::HContainer<T_sR> *sR_template,
        const UnitCell *ucell,
        const BasisFlattenedIndexing &basis,
        const Parallel_Blkcyclic &layout,
        TwoCenterIntegrator *intor,
        bool need_force);

    /// All ket derivatives in one direction, also used by the hybrid overlap force.
    const hamilt::HContainer<double> &gradient(int dir) const { return derivatives_.gradient(dir); }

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

    // One common sparse topology per direction. Each local column belongs to
    // exactly one ket atom, including all periodic images of that atom.
    std::vector<int> column_atom_;
    TD_OverlapDerivatives derivatives_;
    // The bra velocity contracts the Hessian. Only allocated for forces.
    TD_OverlapDerivatives::Components cr_;
};

} // namespace module_rt

#endif // TD_MOVING_GAUGE_H
