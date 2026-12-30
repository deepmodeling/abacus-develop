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
// The distance_rule distance switch uses two compositions for Bloch samples and
// three at Gamma. Retain its original evaluation order near the cutoff.
template<int iterations>
#ifdef __CUDACC__
__host__ __device__
#endif
inline Switch distance_switch(double difference)
{
    double u = difference / partition_width;
    double slope = -.5 / partition_width;
    for (int k = 0; k < iterations; ++k)
    {
        slope *= 1.5 * (1 - u * u);
        u *= 1.5 - .5 * u * u;
    }
    return {.5 * (1 - u), slope};
}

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
    Switch taper = smooth_switch(x, Partition::ssf);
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

#ifdef __CUDACC__
__host__ __device__
#endif
/// Evaluate the radius-adjusted pair switch and its derivative.
inline Switch pair_switch(double mu, double adjustment, Partition kind)
{
    const double width = kind == Partition::ssf ? .64 : 1.;
    const double u = (mu + adjustment * (1 - mu * mu)) / width;
    Switch factor = smooth_switch(u, kind);
    factor.slope *= (1 - 2 * adjustment * mu) / width;
    return factor;
}

/// Collect the images that compete for a central quadrature weight.
struct PartitionSites
{
    Points centers;
    std::vector<int> owners;
    double radius;
    Partition kind;
    PartitionSites() = default;
    PartitionSites(const Geometry& g, int a, const Point& center, Partition rule)
        : radius(g.grid_radius), kind(rule)
    {
        centers.push_back(center);
        owners.push_back(a);
        const double reach = kind == Partition::distance ? g.partition_radius : 2 * radius;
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
