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
    const double inv = 8. / radius;
    const double x = distance * inv - 7.;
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
    Points centers;
    std::vector<int> owners;
    double radius;
    PartitionSites() = default;
    PartitionSites(const Geometry& g, int a, const Point& center)
        : radius(g.grid_radius)
    {
        centers.push_back(center);
        owners.push_back(a);
        const double reach = 2 * radius;
        for (size_t j = 0; j < g.images.size(); ++j)
        {
            const double d = (g.centers[j] - center).norm();
            if (d <= 1.e-8 || d >= reach) continue;
            centers.push_back(g.centers[j]);
            owners.push_back(g.images[j].first);
        }
    }
};

/// Compaction preserves shell order. The forward pass includes the partition in the measure.
struct ShellPoint
{
    double x;
    double y;
    double z;
    double measure;
    int shell;
};

using FinePoints = std::vector<ShellPoint>;
template<class Device>
void partition_weights(const PartitionSites& sites, FinePoints& points);
template<class Device>
void partition_forces(const PartitionSites& sites, const FinePoints& points, const double* seed, Row& forces, int nat);

}
#endif
