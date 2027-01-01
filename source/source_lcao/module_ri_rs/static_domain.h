#ifndef ABACUS_RIRS_STATIC_DOMAIN_H
#define ABACUS_RIRS_STATIC_DOMAIN_H
#include "precision.h"
#include "geometry.h"
#include "sparse_grid.h"
#include <map>

namespace rirs
{
namespace sparse
{
/// Value and radial derivative of a compact SSF interaction window.
inline Switch cutoff_window(double distance, double radius, double width)
{
    if (!width) return {1., 0.};
    const double u = 1. + 2. * (distance - radius) / width;
    Switch s = smooth_switch(u, SwitchKind::ssf);
    s.slope *= 2. / width;
    return s;
}

/// Combined image weight and its negative coordinate and strain derivatives.
struct PairWindow
{
    double weight = 0.;
    Vec3d gradient;
    std::array<double, 9> strain{};

    // Periodic aliases contribute one row with weight 1-product(1-s).
    // The rigid point offset does not stretch with the lattice.
    void merge(double value, const Vec3d& force, const Vec3d& bond)
    {
        gradient = (1.-value)*gradient+(1.-weight)*force;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                strain[3*i+j] = (1.-value)*strain[3*i+j]+(1.-weight)*force[i]*bond[j];
        weight += (1.-weight)*value;
    }

    void pullback(int nat, int iat, int jat, double seed, RealArray& forces) const
    {
        for (int i = 0; i < 3; ++i)
        {
            const double force = seed*gradient[i];
            forces[3*iat+i] -= force;
            forces[3*jat+i] += force;
        }
        if (forces.size() > size_t(3*nat))
            for (int i = 0; i < 9; ++i) forces[3*nat+i] += seed*strain[i];
    }
};

/// BvK period with direct cyclic indexing.
inline BvkPeriod periods(const BvkMesh& mesh, int nao_cell)
{
    return {nao_cell, mesh.period};
}

/// Exact minimum over BvK images inside the search sphere, also for oblique cells.
class BvkNeighbors
{
    static constexpr double shell_tolerance = 1.e-10;
    Vec3List centers;
    std::vector<std::pair<int, int>> images;
    std::unique_ptr<ImageBins> bins;
  public:
    BvkNeighbors(const AtomGeometry& geom, const BvkMesh& mesh, double radius)
    {
        const ModuleBase::Matrix3 dual = geom.lattice.Inverse().Transpose();
        int extent[3];
        for (int i = 0; i < 3; ++i)
        {
            Vec3d axis;
            axis[i] = 1.;
            extent[i] = 1 + int(radius * (axis * dual).norm());
        }
        for (int x = -extent[0]; x <= extent[0]; ++x)
            for (int y = -extent[1]; y <= extent[1]; ++y)
                for (int z = -extent[2]; z <= extent[2]; ++z)
                {
                    const CellIndex t{x,y,z};
                    const int r = mesh.index(t);
                    const Vec3d shift = Vec3d(x,y,z) * geom.lattice;
                    for (size_t iat = 0; iat < geom.origins.size(); ++iat)
                    {
                        const Vec3d center = geom.centers[geom.origins[iat]] + shift;
                        centers.push_back(center);
                        images.emplace_back(iat, r);
                    }
                }
        constexpr double bin_width_bohr = 6.;
        bins.reset(new ImageBins(centers, bin_width_bohr));
    }

    /// Return one entry per atom and cyclic image, in stable order.
    std::vector<ImagePair> near(const Vec3d& p, double radius) const
    {
        std::map<std::pair<int, int>, double> distances;
        const double search = radius + shell_tolerance;
        for (size_t i : bins->within(centers, p, search))
        {
            const double d = (centers[i] - p).norm();
            const std::pair<int, int>& id = images[i];
            if (!distances.count(id) || d < distances[id]) distances[id] = d;
        }
        std::vector<ImagePair> neighbors;
        for (const std::pair<const std::pair<int, int>, double>& it : distances)
            neighbors.push_back({it.first.first, it.first.second, it.second});
        return neighbors;
    }

    // Merge periodic aliases as 1 - product(1-s). Each image contributes
    // its own separation to strain, including at a minimum-image tie.
    std::vector<PairWindow> windows(const Vec3d& p, const std::vector<ImagePair>& pairs,
                                double radius, double width) const
    {
        std::map<std::pair<int, int>, PairWindow> by_cell;
        const double search = radius + shell_tolerance;
        for (size_t i : bins->within(centers, p, search))
        {
            const Vec3d separation = centers[i] - p;
            const double r = separation.norm();
            const Switch s = cutoff_window(r, radius, width);
            Vec3d force;
            if (s.slope) force = separation*(-s.slope/r);
            by_cell[images[i]].merge(s.value,force,separation);
        }
        std::vector<PairWindow> ordered;
        for (const ImagePair& pair : pairs)
            ordered.emplace_back(std::move(by_cell.at({pair.atom, pair.cell})));
        return ordered;
    }
};

}
}
#endif
