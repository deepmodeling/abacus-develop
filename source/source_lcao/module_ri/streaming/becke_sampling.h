#ifndef ABACUS_RIRS_BECKE_SAMPLING_H
#define ABACUS_RIRS_BECKE_SAMPLING_H

#include "becke_grid.h"
#include "gpu.h"
#include "partition.h"
#include "translation_data.h"
#include <dlfcn.h>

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
    becke.radius = g.grid_radius;
    becke.atoms = g.type.size();
    becke.strain = strain;
    for (const Sublattice& group : grid.sublattices)
    {
        Row images(2 * grid.cells);
        for (int cell = 0; cell < grid.cells; ++cell)
        {
            const SiteSamples& site = group.sites[cell];
            if (site.atom < 0) continue;
            const Point center(site.center[0], site.center[1], site.center[2]);
            const PartitionSites sites(g, site.atom, center, plan);
            if (sites.centers.size() > becke_image_limit) return false;
            append_becke_images(images, cell, sites);
        }
        becke.families.emplace_back(std::move(images));
    }
    return true;
}

class BeckeSampling
{
    BeckeBatch batch = nullptr;
    Buffer images;
    Buffer points;
    Buffer factors;
    int limit = 0;
    double radius = 0.;

  public:
    BeckeSampling(void* library, const GridPlan& plan, bool bloch)
    {
        if (bloch || plan.partition != Partition::becke2 || plan.bragg_fraction) return;
        batch = reinterpret_cast<BeckeBatch>(dlsym(library, "becke_batch"));
        if (!batch) throw std::runtime_error("Missing becke_batch in RIRS_LIB");
    }

    bool enabled() const { return batch != nullptr; }

    bool prepare(const PartitionSites& sites)
    {
        if (!batch || sites.centers.size() > becke_image_limit) return false;
        radius = sites.radius;
        Row centers(2);
        append_becke_images(centers, 0, sites);
        images.load(centers);
        return true;
    }

    // Preserve the host quadrature order, multiplication order and pruning.
    void weights(const GridPlan& plan, const RadialShells& shells, const Point& center,
                 bool periodic, Row& retained)
    {
        if (!limit) limit = sampling_tile_points(0, 5, 16384);
        Row xyz;
        const int extent = shells.size();
        xyz.reserve(size_t(4) * extent);
        for (int j = 0; j < plan.nr; ++j)
        {
            const RadialShell& shell = shells[j];
            for (int k = 0; k < shell.count; ++k)
            {
                const Point q = center + shell.radius * shell.rule->get_grid_coor()[k];
                xyz.insert(xyz.end(), {q.x, q.y, q.z, 0.});
            }
        }
        Row weight(extent);
        points.reserve(size_t(4) * limit);
        factors.reserve(limit);
        for (int first = 0; first < extent; first += limit)
        {
            const int count = std::min(limit, extent - first);
            const double* start = xyz.data() + size_t(4) * first;
            const size_t bytes = sizeof(double) * count;
            if (cudaMemcpy(points.data, start, 4 * bytes, cudaMemcpyHostToDevice) != cudaSuccess)
                throw std::runtime_error("RI-RS partition points");
            batch(radius, count, 0, images.data, points.data, nullptr, factors.data);
            if (cudaMemcpy(weight.data() + first, factors.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
                throw std::runtime_error("RI-RS partition weights");
        }
        for (int j = 0; j < plan.nr; ++j)
        {
            const RadialShell& shell = shells[j];
            const double r = shell.radius;
            for (int k = 0; k < shell.count; ++k)
            {
                const int i = shell.first + k;
                const double w = weight[i] * shell.dr * r * r * shell.rule->get_weight()[k];
                if (!(std::abs(w) > plan.cut)) continue;
                const double* q = xyz.data() + size_t(4) * i;
                if (periodic) retained.insert(retained.end(), {double(i), w});
                else retained.insert(retained.end(), {q[0], q[1], q[2], w});
            }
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
        batch(radius, count, strain, images.data, q, bars, factors.data);
        if (cudaMemcpy(partial.data(), factors.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
            throw std::runtime_error("RI-RS partition gradient");
        for (size_t i = 0; i < forces.size(); ++i) forces[i] += partial[i];
    }
};
}
#endif
