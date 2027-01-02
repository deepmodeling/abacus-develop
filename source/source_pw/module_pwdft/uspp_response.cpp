#include "uspp_response.h"

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/tool_quit.h"

#include <cassert>
#include <cstddef>

namespace pw
{
namespace uspp
{
AugmentationResponse::AugmentationResponse(
    const std::vector<double> &occupancies,
    const int atoms,
    const int max_projectors,
    const ModuleBase::ComplexMatrix &potential)
    : occupancies_(occupancies), potential_(potential)
{
    atom_stride_ = max_projectors * (max_projectors + 1) / 2;
    spin_stride_ = atoms * atom_stride_;
    const std::size_t expected = static_cast<std::size_t>(potential.nr) * spin_stride_;
    if (occupancies.size() != expected)
    {
        ModuleBase::WARNING_QUIT("AugmentationResponse", "Inconsistent USPP projector occupation dimensions.");
    }
    density_.create(potential.nr, potential.nc);
}

Moment AugmentationResponse::moment(
    const int atom,
    const ModuleBase::Vector3<double> &tau,
    const ModuleBase::Vector3<double> *g,
    const ModuleBase::ComplexMatrix &transforms)
{
    Moment sum = {};
    const int pairs = transforms.nr;
    const int npw = transforms.nc;
    if (npw == 0 || pairs == 0)
    {
        return sum;
    }
    assert(npw == potential_.nc && pairs <= atom_stride_);
    assert(atom >= 0 && atom * atom_stride_ < spin_stride_);

    // Contract the packed projector density first. B is real and its
    // off-diagonal multiplicities are already included in becsum. One
    // real GEMM applies it to both columns of each complex Fourier mode.
    const int width = 2 * npw;
    const double *const weights = occupancies_.data() + atom * atom_stride_;
    const double *const transform = reinterpret_cast<const double *>(transforms.c);
    double *const density = reinterpret_cast<double *>(density_.c);
    BlasConnector::gemm(
        'N', 'N', potential_.nr, width, pairs, 1.0, weights, spin_stride_, transform, width, 0.0, density, width);

    const std::complex<double> phase_unit = ModuleBase::NEG_IMAG_UNIT * ModuleBase::TWO_PI;
    for (int k = 0; k < npw; ++k)
    {
        std::complex<double> coupling = 0.0;
        for (int spin = 0; spin < potential_.nr; ++spin)
        {
            const std::complex<double> v = potential_(spin, k);
            coupling += std::conj(v) * density_(spin, k);
        }
        const std::complex<double> angle = phase_unit * (g[k] * tau);
        const std::complex<double> translated = coupling * ModuleBase::libm::exp(angle);
        for (int axis = 0; axis < 3; ++axis)
        {
            sum[axis] += g[k][axis] * translated;
        }
    }
    return sum;
}
} // namespace uspp
} // namespace pw
