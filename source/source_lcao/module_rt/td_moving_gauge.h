#ifndef TD_MOVING_GAUGE_H
#define TD_MOVING_GAUGE_H

#include "source_base/basis_flattened_indexing.h"
#include "source_base/matrix.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/vector3.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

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

    /**
     * @brief Accumulate Fourier-transformed derivatives in column-major D(k) matrices.
     * @param hk_ld Leading dimension, equal to the local row count.
     * @note Zero the output matrices before computing a fresh transform.
     */
    template <typename TK>
    void get_D_k(
        int iat,
        const ModuleBase::Vector3<double> &kvec_d,
        TK *Dk_x,
        TK *Dk_y,
        TK *Dk_z,
        int hk_ld,
        const HybridPhase *hybrid) const;

    /**
     * @brief Accumulate the moving spatial gauge correction in P_k.
     * Uses UnitCell velocities in Hartree atomic units and returns the correction
     * in Rydberg units through P_k, including the factor of two in the conversion.
     */
    template <typename TK>
    void get_P_k(
        const UnitCell *ucell,
        const ModuleBase::Vector3<double> &kvec_d,
        TK *P_k,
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
    int nat_ = 0;

    std::vector<std::unique_ptr<hamilt::HContainer<double>>> dr_x_;
    std::vector<std::unique_ptr<hamilt::HContainer<double>>> dr_y_;
    std::vector<std::unique_ptr<hamilt::HContainer<double>>> dr_z_;
    // The ket atom labels the force; the bra velocity contracts the Hessian.
    std::array<std::vector<std::unique_ptr<hamilt::HContainer<double>>>, 3> cr_;
};

} // namespace module_rt

#endif // TD_MOVING_GAUGE_H
