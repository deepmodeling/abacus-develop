#ifndef ABACUS_RIRS_STATIC_FIT_H
#define ABACUS_RIRS_STATIC_FIT_H

#include "shared_support.h"

namespace rirs
{
namespace sparse
{
/// A single set of controls for SCF, shared projection and its derivatives.
struct FitParams
{
    const BvkMesh& mesh;
    int alpha;
    int rank;
    int size;
    MPI_Comm comm;
    const AoTiling& shells;
    const DmReader& read_dm;
    const FitDomains& support;
    const FitOptions& options;
    double omega;
};

/// Assemble the windowed interaction of one point owner.
template<class Device>
inline RealArray project(const FitDomains& support, int iat, const std::vector<ImagePair>& neighbors,
                   const AtomGeometry& geom, const BvkMesh& mesh, const FockGrid<Device>& sites, AtomQuadrature<Device>& shell_grid,
                   const BvkNeighbors& bins, double radius, double taper)
{
    RealArray packed = support.project(iat, neighbors, mesh, sites, shell_grid, nullptr);
    const Vec3d center = geom.centers[geom.origins[iat]];
    const std::vector<PairWindow> windows = bins.windows(center, neighbors, radius, taper);
    size_t pos = 0;
    for (size_t j = 0; j < neighbors.size(); ++j)
    {
        const size_t v_elems = size_t(sites.site(iat).rows)*sites.site(neighbors[j].atom).rows;
        const double w = windows[j].weight;
        if (w != 1.)
            for (size_t i = 0; i < v_elems; ++i) packed[pos+i] *= w;
        pos += v_elems;
    }
    return packed;
}

/// Sample compact AO columns on each point owner in a common Cartesian frame.
template<class Device>
inline std::vector<AoSamples> sample_fit_nao(const AtomGeometry& geom, const NaoTable<Device>& basis, const BvkMesh& mesh,
                                  const Vec3List& points, int alpha)
{
    const int nat = geom.type.size();
    const ImageBins images(geom.centers, geom.grid_radius);
    std::vector<AoSamples> samples(nat);
    for (int iat = 0; iat < nat; ++iat)
    {
        const QuadPoints local = atom_points(geom,points,alpha,iat);
        NaoGrid<Device> nao_grid(basis,local,geom,mesh,images,iat);
        samples[iat].rows = dimension(local.size());
        samples[iat].phi = nao_grid.nao_values();
        samples[iat].columns = std::move(nao_grid.columns);
    }
    return samples;
}

/// Build the static interaction before assigning AO pairs to density owners.
template<class Device, class NaoShells>
std::unique_ptr<FockGrid<Device>> fit_grid(const AtomGeometry& geom, const NaoShells& basis, const Vec3List& points,
                                       const FitParams& parameters, std::unique_ptr<AtomQuadrature<Device>>* retained)
{
    const BvkMesh& mesh = parameters.mesh;
    const int rank = parameters.rank;
    const int size = parameters.size;
    const int alpha = parameters.alpha;
    const MPI_Comm comm = parameters.comm;
    const AoTiling& shells = parameters.shells;
    const DmReader& read_dm = parameters.read_dm;
    const double omega = parameters.omega;
    const FitOptions& options = parameters.options;
    const double radius = options.radius;
    const int nat = geom.type.size();
    const int nao_cell = geom.ao.back();
    const BvkPeriod bvk = periods(mesh, nao_cell);
    DmWeights weights(shells, read_dm, comm, options.floor);
    const BvkNeighbors bins(geom, mesh, radius);
    const ImageBins images(geom.centers, geom.grid_radius);
    std::unique_ptr<AtomQuadrature<Device>> shell_grid(new AtomQuadrature<Device>(geom,mesh,basis,options,omega,rank,size,comm));
    std::vector<AoSamples> samples = sample_fit_nao(geom,shell_grid->orbitals,mesh,points,alpha);
    std::unique_ptr<FockGrid<Device>> fock_grid(new FockGrid<Device>(shells, samples, options.cache_mb));
    typename Device::Matrices matrices;
    const FitDomains& support = parameters.support;
    for (int batch = 0; batch < nat; batch += size)
    {
        const int iat = batch + rank;
        if (iat >= nat)
        {
            weights.idle();
            continue;
        }
        const AoSamples s = support.samples(iat, *fock_grid, bvk);
        shell_grid->z[iat] = shell_grid->fit(images, s, iat, weights, support.scales[iat], options.ridge, matrices);
    }
    matrices.clear();
    shell_grid->publish(support.scales,rank,size,comm);
    for (int iat = rank; iat < nat; iat += size)
    {
        const Vec3d center = geom.centers[geom.origins[iat]];
        const std::vector<ImagePair> neighbors = bins.near(center, radius);
        const RealArray v = project(support, iat, neighbors, geom, mesh, *fock_grid, *shell_grid, bins, radius, options.taper);
        fock_grid->store(iat, neighbors, v);
    }
    shell_grid->green.reset_proj();
    if (retained) *retained = std::move(shell_grid);
    return fock_grid;
}
}
}
#endif
