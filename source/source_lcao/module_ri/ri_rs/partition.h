#ifndef ABACUS_RIRS_PARTITION_H
#define ABACUS_RIRS_PARTITION_H

#include "quadrature.h"
#include "sampling.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace rirs
{
// The legacy distance switch uses two compositions for Bloch samples and
// three at Gamma. Retain its original evaluation order near the cutoff.
template<int iterations>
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

template<int iterations>
inline double partition_response(const Row& r, Row* grad)
{
    const double nearest = *std::min_element(r.begin(), r.end());
    if (grad) grad->assign(r.size(), 0.);
    if (r[0] >= nearest + partition_width) return 0.;
    Row weights(r.size());
    double total = 0.;
    for (size_t i = 0; i < r.size(); ++i)
    {
        if (r[i] >= nearest + partition_width) continue;
        double w = 1.;
        for (size_t j = 0; j < r.size(); ++j)
        {
            if (i == j || r[j] >= r[i] + partition_width) continue;
            const double difference = r[i] - r[j];
            w *= distance_switch<iterations>(difference).value;
        }
        weights[i] = w;
        total += w;
    }
    const double own = weights[0] / total;
    if (!grad) return own;
    for (size_t i = 0; i < r.size(); ++i)
    {
        if (!weights[i]) continue;
        const double adj = ((i == 0) - own) * weights[i] / total;
        for (size_t j = 0; j < r.size(); ++j)
        {
            if (i == j || r[j] >= r[i] + partition_width) continue;
            const double difference = r[i] - r[j];
            const Switch factor = distance_switch<iterations>(difference);
            const double change = adj * factor.slope / factor.value;
            (*grad)[i] += change;
            (*grad)[j] -= change;
        }
    }
    return own;
}

// Full weight to 3/4 R, C3 decay to zero at R. Host and device evaluate the
// same competitors in the same image order.
#ifdef __CUDACC__
__host__ __device__
#endif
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
inline double becke_factor(const Switch& taper, const Switch& pair)
{
    return (1. - taper.value) + taper.value * pair.value;
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline Switch pair_switch(double mu, double adjustment, Partition kind)
{
    const double width = kind == Partition::ssf ? .64 : 1.;
    const double u = (mu + adjustment * (1 - mu * mu)) / width;
    Switch factor = smooth_switch(u, kind);
    factor.slope *= (1 - 2 * adjustment * mu) / width;
    return factor;
}

inline double bragg_adjustment(double bi, double bj)
{
    const double a = .25 * (bj / bi - bi / bj);
    const double upper = std::min(.5, a);
    return std::max(-.5, upper);
}

struct PartitionSites
{
    Points centers;
    std::vector<int> owners;
    Row bragg;
    double radius;
    Partition kind;
    double bragg_fraction;

    PartitionSites(const Points& sites, const std::vector<int>& atoms, const Row& radii,
                   double cutoff, Partition rule, double fraction)
        : centers(sites), owners(atoms), bragg(radii), radius(cutoff), kind(rule), bragg_fraction(fraction)
    {
    }

    PartitionSites(const Geometry& g, int a, const Point& center, const GridPlan& grid)
        : radius(g.grid_radius), kind(grid.partition), bragg_fraction(grid.bragg_fraction)
    {
        centers.push_back(center);
        owners.push_back(a);
        const double reach = kind == Partition::legacy ? g.partition_radius : 2 * radius;
        for (size_t j = 0; j < g.images.size(); ++j)
        {
            const double d = (g.centers[j] - center).norm();
            if (d <= 1.e-8 || d >= reach) continue;
            centers.push_back(g.centers[j]);
            owners.push_back(g.images[j].first);
        }
        if (kind != Partition::legacy && bragg_fraction)
            for (const int b : owners)
            {
                const std::string& element = g.species[g.type[b]];
                const double r = bragg_bohr(element);
                bragg.push_back(r);
            }
    }
};

// Scratch for one thread. Image 0 owns the integration point. The taper
// gives all grids the same point-centred set of competitors, even across
// periodic boundaries. A departing image loses both its own product and
// its influence on every other product, with zero slope at the boundary.
class PartitionPoint
{
    Row distances;
    std::vector<size_t> selected;
    std::vector<Switch> taper;
    Row product;
    Row grad;

    struct Pair
    {
        double inv;
        double mu;
        Switch factor;
    };

    Pair compare(const PartitionSites& sites, size_t i, size_t j) const
    {
        const size_t a = selected[i];
        const size_t b = selected[j];
        const double inv = 1. / (sites.centers[b] - sites.centers[a]).norm();
        const double mu = (distances[i] - distances[j]) * inv;
        double adjustment = 0.;
        if (sites.bragg_fraction)
            adjustment = sites.bragg_fraction * bragg_adjustment(sites.bragg[a], sites.bragg[b]);
        const Switch factor = pair_switch(mu, adjustment, sites.kind);
        return {inv, mu, factor};
    }

    double normalized(const PartitionSites& sites, int nat, double weighted, Row* forces)
    {
        const size_t n = distances.size();
        product.resize(n);
        taper.resize(n);
        for (size_t i = 0; i < n; ++i)
            taper[i] = partition_taper(distances[i], sites.radius);
        double total = 0.;
        for (size_t i = 0; i < n; ++i)
        {
            double p = taper[i].value;
            for (size_t j = 0; j < n && p; ++j)
            {
                if (i == j) continue;
                const Pair pair = compare(sites, i, j);
                p *= becke_factor(taper[j], pair.factor);
            }
            if (!i && !p) return 0.;
            product[i] = p;
            total += p;
        }
        const double own = product[0] / total;
        if (!forces || !own) return own;
        grad.assign(n, 0.);
        for (size_t i = 0; i < n; ++i)
        {
            if (!product[i]) continue;
            // weighted already includes the normalized weight. Cancel
            // that factor analytically before differentiating log(P_i).
            const double adj = weighted * ((i == 0) - product[i] / total);
            grad[i] += adj * taper[i].slope / taper[i].value;
            for (size_t j = 0; j < n; ++j)
            {
                if (i == j) continue;
                const Pair pair = compare(sites, i, j);
                const double s = pair.factor.value;
                const double factor = becke_factor(taper[j], pair.factor);
                const double bar = adj / factor;
                grad[j] += bar * (s - 1) * taper[j].slope;
                const double c = bar * taper[j].value * pair.factor.slope * pair.inv;
                if (!c) continue;
                grad[i] += c;
                grad[j] -= c;
                // d mu also contains -mu dR_ij/R_ij. Use the full image
                // separation for the virial, including same-owner pairs.
                const size_t a = selected[i];
                const size_t b = selected[j];
                const Point bond = sites.centers[b] - sites.centers[a];
                const Point force = bond * (pair.mu * c * pair.inv);
                add_image_force(*forces, nat, sites.owners[a], sites.owners[b], bond, force);
            }
        }
        return own;
    }

  public:
    template<int iterations>
    double weight(const PartitionSites& sites, const Point& q, int nat, double weighted, Row* forces)
    {
        const bool legacy = sites.kind == Partition::legacy;
        const double own = (q - sites.centers[0]).norm();
        if (!legacy && own >= sites.radius) return 0.;
        const double bound = legacy ? own + 2 * partition_width : sites.radius;
        distances.clear();
        selected.clear();
        for (size_t j = 0; j < sites.centers.size(); ++j)
        {
            const double d = (q - sites.centers[j]).norm();
            if (legacy && own >= d + partition_width) return 0.;
            if (d >= bound) continue;
            distances.push_back(d);
            selected.push_back(j);
        }
        Row* slopes = forces ? &grad : nullptr;
        const double part = legacy ? partition_response<iterations>(distances, slopes)
                                   : normalized(sites, nat, weighted, forces);
        if (!forces || !part) return part;
        // The point moves with image 0, at fixed Cartesian offset.
        const double scale = legacy ? weighted / part : 1.;
        for (size_t i = 1; i < distances.size(); ++i)
        {
            if (!grad[i] || distances[i] <= 1.e-14) continue;
            const size_t j = selected[i];
            const Point bond = sites.centers[j] - sites.centers[0];
            const Point v = (q - sites.centers[j]) * (scale * grad[i] / distances[i]);
            add_image_force(*forces, nat, sites.owners[0], sites.owners[j], bond, v);
        }
        return part;
    }
};

// CUDA returns dE/dw for direct samples and w dE/dw for translated sites.
template<int iterations>
inline void partition_force(int nat, const PartitionSites& sites, int count, const double* points,
                            const double* bars, Row& forces)
{
    #pragma omp parallel
    {
        Row local(forces.size());
        PartitionPoint sample;
        #pragma omp for schedule(dynamic,64)
        for (int l = 0; l < count; ++l)
        {
            const double* t = points + size_t(4) * l;
            const Point q(t[0], t[1], t[2]);
            const double weighted = bars ? bars[l] * t[3] : t[3];
            sample.weight<iterations>(sites, q, nat, weighted, &local);
        }
        #pragma omp critical
        for (size_t i = 0; i < forces.size(); ++i) forces[i] += local[i];
    }
}

// Each site has one (offset,count) descriptor followed, after the descriptor
// table, by its ordered (x,y,z,atom) images. Image zero carries the point.
constexpr int becke_image_limit = 512;

struct BeckeGrid
{
    double radius = 0.;
    int atoms = 0;
    bool strain = false;
    std::vector<std::vector<double>> families;
};

inline bool device_partition(const GridPlan& plan, bool bloch)
{
    return !bloch && plan.partition == Partition::becke2 && plan.bragg_fraction == 0.;
}

// The CUDA block stores every site image in shared memory before pruning.
inline bool fits_becke_block(const PartitionSites& sites)
{
    return sites.centers.size() <= becke_image_limit;
}

void becke_batch(double radius, int count, int strain_offset, const double* centers,
                 const double* points, const double* bars, double* output);
} // namespace rirs
#endif
