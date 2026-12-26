#include "mt_kernel.h"

#include "source_base/constants.h"

#include <algorithm>
#include <cmath>
#include <complex>

namespace elecstate
{
namespace mt
{
namespace
{
double image_distance(int index, int size, double length)
{
    const int mirror = size - index;
    return length * std::min(index, mirror) / size;
}
} // namespace

// G. J. Martyna and M. E. Tuckerman, J. Chem. Phys. 110, 2810 (1999).
void molecular_screen(const ModulePW::PW_Basis& basis,
                      const unitcell::OrthogonalCell& box,
                      const double volume,
                      const double tpiba,
                      std::vector<double>& screen)
{
    const double shortest = *std::min_element(box.lengths.begin(), box.lengths.end());
    const double alpha = 7.0 / shortest;
    const double origin = 2.0 * alpha / std::sqrt(ModuleBase::PI);
    std::vector<double> smooth(basis.nrxx);
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        const int ix = ir / basis.nplane / basis.ny;
        const int iy = ir / basis.nplane % basis.ny;
        const int iz = ir % basis.nplane + basis.startz_current;
        const double x = image_distance(ix, basis.nx, box.lengths[0]);
        const double y = image_distance(iy, basis.ny, box.lengths[1]);
        const double z = image_distance(iz, basis.nz, box.lengths[2]);
        const double r2 = x * x + y * y + z * z;
        const double r = std::sqrt(r2);
        const double ar = alpha * r;
        smooth[ir] = r == 0.0 ? origin : std::erf(ar) / r;
    }

    // real2recip gives a cell average. The kernel needs an integral.
    std::vector<std::complex<double>> transform(basis.npw);
    basis.real2recip(smooth.data(), transform.data());
    const double b = 0.25 / (alpha * alpha);
    screen.resize(basis.npw);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const double g2 = basis.gg[ig] * tpiba * tpiba;
        const double exponent = -b * g2;
        // At zero retain the finite integral of erfc(alpha*r)/r.
        const double tail = g2 == 0.0 ? b : -std::exp(exponent) / g2;
        screen[ig] = ModuleBase::e2 * (volume * transform[ig].real() + ModuleBase::FOUR_PI * tail);
    }
}

SlabScreen slab_screen(const ModuleBase::Vector3<double>& g, const unitcell::SlabCell& slab)
{
    const double g2 = g.norm2();
    const double radius = slab.length * 0.5;
    if (g2 == 0.0)
    {
        // The charged-plane reference is zero at the source. Integrating
        // -2 pi |z| from -L/2 to L/2 gives -pi L^2/2 before conversion to Ry.
        return {-ModuleBase::e2 * ModuleBase::TWO_PI * radius * radius, 0.0};
    }

    const double gn = g * slab.normal;
    const ModuleBase::Vector3<double> parallel = g - slab.normal * gn;
    const double k = parallel.norm();
    const double index = gn * radius / ModuleBase::PI;
    const long mode = std::lround(index);
    const double parity = mode % 2 == 0 ? 1.0 : -1.0;
    const double exponent = -radius * k;
    const double value = -ModuleBase::e2 * ModuleBase::FOUR_PI * parity * std::exp(exponent) / g2;
    // Under an in-plane affine strain, G -> (I - strain^T) G.
    const double derivative = k > 1.0e-14 ? value * (2.0 / g2 + radius / k) : 0.0;
    return {value, derivative};
}

double ionic_span(const std::vector<ModuleBase::Vector3<double>>& positions,
                  const ModuleBase::Vector3<double>& axis,
                  const double length)
{
    std::vector<double> fractions;
    for (const ModuleBase::Vector3<double>& position : positions)
    {
        const double f = (position * axis) / length;
        fractions.push_back(f - std::floor(f));
    }
    if (fractions.empty())
    {
        return 0.0;
    }
    std::sort(fractions.begin(), fractions.end());
    double gap = 1.0 + fractions.front() - fractions.back();
    for (size_t i = 1; i < fractions.size(); ++i)
    {
        const double spacing = fractions[i] - fractions[i - 1];
        gap = std::max(gap, spacing);
    }
    return (1.0 - gap) * length;
}

double multiplicity(const ModulePW::PW_Basis& basis, const int ig)
{
    if (!basis.gamma_only)
    {
        return 1.0;
    }
    const double index = basis.xprime ? basis.gdirect[ig].x : basis.gdirect[ig].y;
    const int n = basis.xprime ? basis.nx : basis.ny;
    const double magnitude = std::abs(index);
    return magnitude == 0.0 || 2.0 * magnitude == n ? 1.0 : 2.0;
}

void project_stress(const ModuleBase::Vector3<double>& normal, ModuleBase::matrix& stress)
{
    ModuleBase::matrix plane(3, 3);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            plane(i, j) = (i == j ? 1.0 : 0.0) - normal[i] * normal[j];
        }
    }
    stress = plane * stress * plane;
}
} // namespace mt
} // namespace elecstate
