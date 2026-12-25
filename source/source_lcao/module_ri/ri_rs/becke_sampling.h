#ifndef ABACUS_RIRS_BECKE_SAMPLING_H
#define ABACUS_RIRS_BECKE_SAMPLING_H

#include "gpu.h"
#include "partition.h"
#include "translations.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cuda_runtime.h>
#include <stdexcept>
#include <utility>
#include <vector>

namespace rirs
{
inline void append_becke_images(Row& images, int cell, const PartitionSites& sites)
{
    images[2 * cell] = double(images.size());
    images[2 * cell + 1] = double(sites.centers.size());
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        const Point& p = sites.centers[i];
        images.insert(images.end(), {p.x, p.y, p.z, double(sites.owners[i])});
    }
}

inline bool becke_families(const Geometry& g, const GridPlan& plan, const TranslationGrid& grid,
                           bool strain, BeckeGrid& becke)
{
    becke.families.clear();
    becke.radius = g.grid_radius;
    becke.atoms = g.type.size();
    becke.strain = strain;
    for (const Sublattice& group : grid.sublattices)
    {
        const size_t descriptors = size_t(2) * grid.cells;
        Row images(descriptors);
        for (int cell = 0; cell < grid.cells; ++cell)
        {
            const SiteSamples& site = group.sites[cell];
            if (site.atom < 0) continue;
            const Point center(site.center[0], site.center[1], site.center[2]);
            const PartitionSites sites(g, site.atom, center, plan);
            if (!fits_becke_block(sites)) return false;
            append_becke_images(images, cell, sites);
        }
        becke.families.emplace_back(std::move(images));
    }
    return true;
}

// Build each species' radial rules once per quadrature pass.
inline std::vector<RadialShells> radial_shells(const Geometry& g, const GridPlan& plan)
{
    std::vector<RadialShells> shells;
    const bool scaled = plan.pruned || plan.map >= GridPlan::m4;
    for (const std::string& element : g.species)
    {
        const double bragg = scaled ? bragg_bohr(element) : 0.0;
        shells.emplace_back(plan, g.grid_radius, bragg);
    }
    return shells;
}

// Equal-radius Becke2 samples can use the device for both passes. A site
// beyond the shared-memory bound must use the host rule in both directions.
class BeckeSampling
{
    bool use_device = false;
    Buffer images;
    Buffer points;
    Buffer factors;
    int limit = 0;
    double radius = 0.;

  public:
    BeckeSampling(const GridPlan& plan, bool bloch)
    {
        use_device = device_partition(plan, bloch);
    }

    bool enabled() const { return use_device; }

    bool prepare(const PartitionSites& sites)
    {
        if (!enabled() || !fits_becke_block(sites)) return false;
        radius = sites.radius;
        Row centers(2);
        append_becke_images(centers, 0, sites);
        images.load(centers);
        return true;
    }

    // Preserve shell order across host threads. Only Bloch distributes shells by rank.
    template <int iterations>
    void screen(const GridPlan& plan, const RadialShells& shells, const PartitionSites& sites,
                const Point& center, int nat, int rank, int size, bool periodic, bool device, Row& retained)
    {
        if (device)
        {
            weights(plan, shells, center, periodic, retained);
            return;
        }
        std::vector<Row> rings(plan.nr);
#pragma omp parallel for schedule(dynamic)
        for (int j = rank; j < plan.nr; j += size)
        {
            const RadialShell& shell = shells[j];
            const double r = shell.radius;
            PartitionPoint sample;
            for (int k = 0; k < shell.count; ++k)
            {
                const Point q = center + r * shell.rule->get_grid_coor()[k];
                const double part = sample.weight<iterations>(sites, q, nat, 0.0, nullptr);
                const double w = part * shell.dr * r * r * shell.rule->get_weight()[k];
                if (!(std::abs(w) > plan.cut)) continue;
                if (periodic) rings[j].insert(rings[j].end(), {double(shell.first + k), w});
                else rings[j].insert(rings[j].end(), {q.x, q.y, q.z, w});
            }
        }
        for (const Row& ring : rings) retained.insert(retained.end(), ring.begin(), ring.end());
    }

    // Stream complete or partial shells in Lebedev order. The point index
    // carried by a translated site is relative to the full unfiltered grid.
    void weights(const GridPlan& plan, const RadialShells& shells, const Point& center,
                 bool periodic, Row& retained)
    {
        if (!limit) limit = sampling_tile_points(0, 5, 16384);
        const int extent = shells.size();
        const int batch = std::min(limit, extent);
        const size_t coordinates = size_t(4) * batch;
        Row xyz(coordinates);
        Row weight(batch);
        points.reserve(coordinates);
        factors.reserve(batch);
        int shell = 0;
        for (int first = 0; first < extent; )
        {
            const int left = extent - first;
            const int count = std::min(batch, left);
            int next = shell;
            for (int i = 0; i < count; ++i)
            {
                const RadialShell& ring = shells[next];
                const int k = first + i - ring.first;
                const Point q = center + ring.radius * ring.rule->get_grid_coor()[k];
                xyz[4*i] = q.x;
                xyz[4*i+1] = q.y;
                xyz[4*i+2] = q.z;
                if (k + 1 == ring.count) ++next;
            }
            const size_t bytes = sizeof(double) * count;
            const size_t xyz_bytes = 4 * bytes;
            if (cudaMemcpy(points.data, xyz.data(), xyz_bytes, cudaMemcpyHostToDevice) != cudaSuccess)
                throw std::runtime_error("RI-RS partition points");
            becke_batch(radius, count, 0, images.data, points.data, nullptr, factors.data);
            if (cudaMemcpy(weight.data(), factors.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
                throw std::runtime_error("RI-RS partition weights");
            for (int i = 0; i < count; ++i)
            {
                const RadialShell& ring = shells[shell];
                const int k = first + i - ring.first;
                const double r = ring.radius;
                const double w = weight[i] * ring.dr * r * r * ring.rule->get_weight()[k];
                if (k + 1 == ring.count) ++shell;
                if (!(std::abs(w) > plan.cut)) continue;
                if (periodic) retained.insert(retained.end(), {double(first + i), w});
                else retained.insert(retained.end(), {xyz[4*i], xyz[4*i+1], xyz[4*i+2], w});
            }
            first += count;
        }
    }

    void accumulate(int count, int nat, const double* q, const double* bars, Row& forces)
    {
        const int strain = forces.size() > size_t(3) * nat ? 3 * nat : 0;
        Row partial(forces.size());
        const size_t bytes = partial.size() * sizeof(double);
        factors.reserve(partial.size());
        if (cudaMemset(factors.data, 0, bytes) != cudaSuccess)
            throw std::runtime_error("RI-RS partition gradient initialization");
        becke_batch(radius, count, strain, images.data, q, bars, factors.data);
        if (cudaMemcpy(partial.data(), factors.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
            throw std::runtime_error("RI-RS partition gradient");
        for (size_t i = 0; i < forces.size(); ++i) forces[i] += partial[i];
    }
};
} // namespace rirs
#endif
