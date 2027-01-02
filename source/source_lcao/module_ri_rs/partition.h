#ifndef ABACUS_RIRS_PARTITION_H
#define ABACUS_RIRS_PARTITION_H

#include "precision.h"
#include "geometry.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace rirs
{
// Full weight to 3/4 R, C3 decay to zero at R. Host and device evaluate the
// same competitors in the same image order.
#ifdef __CUDACC__
__host__ __device__
#endif
/// Fade the partition at the edge of atomic support.
inline Switch partition_taper(double distance, double radius)
{
    constexpr double taper_scale = 8.;
    constexpr double taper_shift = 7.;
    const double inv = taper_scale / radius;
    const double x = distance * inv - taper_shift;
    Switch taper = smooth_switch(x, SwitchKind::ssf);
    taper.slope *= inv;
    return taper;
}

#ifdef __CUDACC__
__host__ __device__
#endif
/// Combine a pair weight with the finite support taper.
inline double becke_factor(const Switch& taper, const Switch& pair)
{
    return (1. - taper.value) + taper.value * pair.value;
}

/// Collect the images that compete for a central quadrature weight.
struct PartitionSites
{
    Vec3List centers;
    std::vector<int> owners;
    double radius;
    PartitionSites() = default;
    PartitionSites(const AtomGeometry& geom, int iat, const Vec3d& center)
        : radius(geom.grid_radius)
    {
        centers.push_back(center);
        owners.push_back(iat);
        constexpr double site_dist_tol = 1.e-8; // bohr
        const double reach = 2 * radius;
        for (size_t j = 0; j < geom.images.size(); ++j)
        {
            const double d = (geom.centers[j] - center).norm();
            if (d <= site_dist_tol || d >= reach) continue;
            centers.push_back(geom.centers[j]);
            owners.push_back(geom.images[j].first);
        }
    }
};

/// Compaction preserves shell order. The forward pass includes the partition in the quadrature weight.
struct QuadPoint
{
    double x;
    double y;
    double z;
    double quad_weight;
    int shell;
};

using QuadPoints = std::vector<QuadPoint>;
template<class Device>
void becke_weights(const PartitionSites& sites, QuadPoints& points);
template<class Device>
void becke_forces(const PartitionSites& sites, const QuadPoints& points, const double* seed, RealArray& forces, int nat);

}
#endif
