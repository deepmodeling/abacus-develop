#ifndef TD_OVERLAP_GRAD_H
#define TD_OVERLAP_GRAD_H

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <array>
#include <memory>

namespace module_rt
{

/// Real-space overlap gradients shared by propagation and forces.
/// Each column stores only the derivative of its ket orbital with respect
/// to its center. The full overlap derivative also includes the bra term.
class TD_OverlapGrad
{
  public:
    using Components = std::array<std::unique_ptr<hamilt::HContainer<double>>, 3>;

    /// Rebuild on the local atom pairs and periodic images of the current overlap.
    /// When requested, also fill the caller's bra-velocity contractions of the
    /// Hessian in the same integral pass. Gradients alone require no velocities.
    template <typename TR>
    void build(const hamilt::HContainer<TR> &sr,
               const UnitCell &ucell,
               const BasisFlattenedIndexing &basis,
               const Parallel_Blkcyclic &layout,
               const TwoCenterIntegrator &intor,
               Components *contracted_hessian);

    const hamilt::HContainer<double> &gradient(int dir) const { return *dr_[dir]; }

  private:
    Components dr_;
};

} // namespace module_rt

#endif // TD_OVERLAP_GRAD_H
