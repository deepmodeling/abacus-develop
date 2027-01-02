#include "clebsch_gordan_coeff.h"

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/tool_quit.h"
#include "source_base/vector3.h"

#include <cmath>
#include <vector>

namespace ModuleBase
{
namespace
{
// Gaunt integral on the unit sphere, with dOmega = dphi d(cos theta).
// For input degrees <= lmax, the triple product has degree <= 4*lmax.
// More than 4*lmax equally spaced azimuths remove every nonconstant Fourier
// mode. The remaining polynomial in cos(theta) is integrated exactly by
// 2*lmax+1 Gauss-Legendre nodes (up to floating-point roundoff).
void sphere_quadrature(const int rings,
                       const int azimuths,
                       std::vector<Vector3<double>>& directions,
                       std::vector<double>& weights)
{
    std::vector<double> heights(rings);
    std::vector<double> ring_weights(rings);
    double* const nodes = heights.data();
    double* const polar_weights = ring_weights.data();
    Integral::Gauss_Legendre_grid_and_weight(rings, nodes, polar_weights);
    const double step = TWO_PI / azimuths;
    for (int ring = 0; ring < rings; ++ring)
    {
        const double z = heights[ring];
        const double radius_squared = 1.0 - z * z;
        const double radius = std::sqrt(radius_squared);
        for (int sector = 0; sector < azimuths; ++sector)
        {
            const int point = ring * azimuths + sector;
            const double phi = step * sector;
            directions[point].x = radius * std::cos(phi);
            directions[point].y = radius * std::sin(phi);
            directions[point].z = z;
            weights[point] = step * ring_weights[ring];
        }
    }
}
} // namespace

Clebsch_Gordan::Clebsch_Gordan() = default;
Clebsch_Gordan::~Clebsch_Gordan() = default;

void Clebsch_Gordan::clebsch_gordan(const int& lli, realArray& ap, IntArray& lpx, IntArray& lpl)
{
    if (lli < 0)
    {
        WARNING_QUIT("Clebsch_Gordan", "Clebsch_Gordan: lmaxkb + 1 < 0");
    }
    if (lli == 0)
    {
        return; // No projector channels.
    }

    const int lmax = lli - 1;
    const int rings = 2 * lmax + 1;
    const int azimuths = 4 * lmax + 1;
    const int points = rings * azimuths;
    const int inputs = lli * lli;
    const int outputs = rings * rings;
    std::vector<Vector3<double>> directions(points);
    std::vector<double> weights(points);
    sphere_quadrature(rings, azimuths, directions, weights);
    matrix harmonics(outputs, points);
    const Vector3<double>* const grid = directions.data();
    YlmReal::Ylm_Real(outputs, points, grid, harmonics);

    ap.create(outputs, inputs, inputs);
    lpx.create(inputs, inputs);
    lpl.create(inputs, inputs, outputs);
    std::vector<double> weighted_product(points);
    const double sparse_cutoff = 1.0e-3;
    for (int j = 0; j < inputs; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            for (int p = 0; p < points; ++p)
            {
                weighted_product[p] = weights[p] * harmonics(i, p) * harmonics(j, p);
            }
            int count = 0;
            for (int k = 0; k < outputs; ++k)
            {
                double integral = 0.0;
                for (int p = 0; p < points; ++p)
                {
                    integral += weighted_product[p] * harmonics(k, p);
                }
                ap(k, i, j) = integral;
                ap(k, j, i) = integral;
                if (std::abs(integral) > sparse_cutoff)
                {
                    lpl(i, j, count) = k;
                    lpl(j, i, count) = k;
                    ++count;
                }
            }
            lpx(i, j) = count;
            lpx(j, i) = count;
        }
    }
}

} // namespace ModuleBase
