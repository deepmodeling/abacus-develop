#ifndef ABACUS_USPP_RESPONSE_H
#define ABACUS_USPP_RESPONSE_H

#include "source_base/complexmatrix.h"
#include "source_base/vector3.h"

#include <array>
#include <complex>
#include <vector>

namespace pw
{
namespace uspp
{
using Moment = std::array<std::complex<double>, 3>;

// Occupancies are stored as [spin][global atom][packed pair], padded to
// the largest species. The transforms contain only this species' pairs.
class AugmentationResponse
{
  public:
    AugmentationResponse(
        const std::vector<double> &occupancies,
        int atoms,
        int max_projectors,
        const ModuleBase::ComplexMatrix &potential);

    // Returns sum_g g exp(-2 pi i g.tau) sum_s conj(V_s) (B_s X).
    // X is either Q or a Cartesian derivative of Q. g is dimensionless.
    Moment moment(
        int atom,
        const ModuleBase::Vector3<double> &tau,
        const ModuleBase::Vector3<double> *g,
        const ModuleBase::ComplexMatrix &transforms);

  private:
    const std::vector<double> &occupancies_;
    const ModuleBase::ComplexMatrix &potential_;
    int atom_stride_;
    int spin_stride_;
    ModuleBase::ComplexMatrix density_;
};
} // namespace uspp
} // namespace pw

#endif // ABACUS_USPP_RESPONSE_H
