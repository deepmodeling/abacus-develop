#ifndef ABACUS_RIRS_STATIC_FIT_H
#define ABACUS_RIRS_STATIC_FIT_H

#include "shared_support.h"

namespace rirs
{
namespace sparse
{
/// A single set of controls for SCF, shared projection and its derivatives.
struct FitParameters
{
    const Mesh& mesh;
    int alpha;
    int rank;
    int size;
    MPI_Comm comm;
    const Shells& shells;
    const Source& source;
    const SharedSupport& support;
    const StaticOptions& options;
    double omega;
};

/// Assemble the windowed interaction of one point owner.
template<class Device>
inline Row project(const SharedSupport& support, int a, const std::vector<Pair>& neighbors,
                   const Geometry& g, const Mesh& mesh, const SparseGrid<Device>& sites, AtomicGrid<Device>& shell_grid,
                   const Neighbors& bins, double radius, double taper)
{
    Row packed = support.project(a, neighbors, mesh, sites, shell_grid, nullptr);
    const Point center = g.centers[g.origins[a]];
    const std::vector<Window> windows = bins.windows(center, neighbors, radius, taper);
    size_t pos = 0;
    for (size_t j = 0; j < neighbors.size(); ++j)
    {
        const size_t words = size_t(sites.site(a).rows)*sites.site(neighbors[j].atom).rows;
        const double w = windows[j].weight;
        if (w != 1.)
            for (size_t i = 0; i < words; ++i) packed[pos+i] *= w;
        pos += words;
    }
    return packed;
}

/// Sample compact AO columns on each point owner in a common Cartesian frame.
template<class Device>
inline std::vector<Samples> site_samples(const Geometry& g, const OrbitalBasis<Device>& basis, const Mesh& mesh,
                                  const Points& points, int alpha)
{
    const int nat = g.type.size();
    const ImageCells images(g.centers, g.grid_radius);
    std::vector<Samples> samples(nat);
    for (int a = 0; a < nat; ++a)
    {
        const FinePoints local = local_points(g,points,alpha,a);
        OrbitalGrid<Device> grid(basis,local,g,mesh,images,a);
        samples[a].rows = dimension(local.size());
        samples[a].phi = grid.values();
        samples[a].columns = std::move(grid.columns);
    }
    return samples;
}

/// Build one geometry's static interaction and bind the AO graph to its owners afterwards.
template<class Device, class Basis>
std::unique_ptr<SparseGrid<Device>> static_fit(const Geometry& g, const Basis& basis, const Points& points,
                                       const FitParameters& parameters, std::unique_ptr<AtomicGrid<Device>>* retained)
{
    const Mesh& mesh = parameters.mesh;
    const int rank = parameters.rank;
    const int size = parameters.size;
    const int alpha = parameters.alpha;
    const MPI_Comm comm = parameters.comm;
    const Shells& shells = parameters.shells;
    const Source& source = parameters.source;
    const double omega = parameters.omega;
    const StaticOptions& options = parameters.options;
    const double radius = options.radius;
    const int nat = g.type.size();
    const int m = g.ao.back();
    const Period bvk = periods(mesh, m);
    Weights weights(shells, source, comm, options.floor);
    const Neighbors bins(g, mesh, radius);
    const ImageCells images(g.centers, g.grid_radius);
    std::unique_ptr<AtomicGrid<Device>> shell_grid(new AtomicGrid<Device>(g,mesh,basis,options,omega,rank,size,comm));
    std::vector<Samples> samples = site_samples(g,shell_grid->orbitals,mesh,points,alpha);
    std::unique_ptr<SparseGrid<Device>> grid(new SparseGrid<Device>(shells, samples, options.cache_mb));
    typename Device::Matrices matrices;
    const SharedSupport& support = parameters.support;
    for (int batch = 0; batch < nat; batch += size)
    {
        const int a = batch + rank;
        if (a >= nat)
        {
            weights.idle();
            continue;
        }
        const Samples s = support.samples(a, *grid, bvk);
        shell_grid->z[a] = shell_grid->fit(images, s, a, weights, support.scales[a], options.ridge, matrices);
    }
    matrices.clear();
    shell_grid->publish(support.scales,rank,size,comm);
    for (int a = rank; a < nat; a += size)
    {
        const Point center = g.centers[g.origins[a]];
        const std::vector<Pair> neighbors = bins.near(center, radius);
        const Row v = project(support, a, neighbors, g, mesh, *grid, *shell_grid, bins, radius, options.taper);
        grid->store(a, neighbors, v);
    }
    shell_grid->green.clear_projection();
    if (retained) *retained = std::move(shell_grid);
    return grid;
}
}
}
#endif
