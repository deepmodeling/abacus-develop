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
struct Window
{
    double weight = 0.;
    Point gradient;
    std::array<double, 9> strain{};

    // Periodic aliases contribute one row with weight 1-product(1-s).
    // The rigid point offset does not stretch with the lattice.
    void merge(double value, const Point& force, const Point& bond)
    {
        gradient = (1.-value)*gradient+(1.-weight)*force;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                strain[3*i+j] = (1.-value)*strain[3*i+j]+(1.-weight)*force[i]*bond[j];
        weight += (1.-weight)*value;
    }

    void pullback(int nat, int a, int b, double seed, Row& forces) const
    {
        for (int i = 0; i < 3; ++i)
        {
            const double force = seed*gradient[i];
            forces[3*a+i] -= force;
            forces[3*b+i] += force;
        }
        if (forces.size() > size_t(3*nat))
            for (int i = 0; i < 9; ++i) forces[3*nat+i] += seed*strain[i];
    }
};

/// BvK period with direct cyclic indexing.
inline Period periods(const Mesh& mesh, int m)
{
    return {m, mesh.period};
}

/// Exact minimum over BvK images inside the search sphere, also for oblique cells.
class Neighbors
{
    static constexpr double shell_tolerance = 1.e-10;
    Points centers;
    std::vector<std::pair<int, int>> images;
    std::unique_ptr<ImageCells> bins;
  public:
    Neighbors(const Geometry& g, const Mesh& mesh, double radius)
    {
        const ModuleBase::Matrix3 dual = g.lattice.Inverse().Transpose();
        int extent[3];
        for (int i = 0; i < 3; ++i)
        {
            Point axis;
            axis[i] = 1.;
            extent[i] = 1 + int(radius * (axis * dual).norm());
        }
        for (int x = -extent[0]; x <= extent[0]; ++x)
            for (int y = -extent[1]; y <= extent[1]; ++y)
                for (int z = -extent[2]; z <= extent[2]; ++z)
                {
                    const CellIndex t{x,y,z};
                    const int r = mesh.index(t);
                    const Point shift = Point(x,y,z) * g.lattice;
                    for (size_t a = 0; a < g.origins.size(); ++a)
                    {
                        const Point center = g.centers[g.origins[a]] + shift;
                        centers.push_back(center);
                        images.emplace_back(a, r);
                    }
                }
        constexpr double bin_width_bohr = 6.;
        bins.reset(new ImageCells(centers, bin_width_bohr));
    }

    /// Return one entry per atom and cyclic image, in stable order.
    std::vector<Pair> near(const Point& p, double radius) const
    {
        std::map<std::pair<int, int>, double> distances;
        const double search = radius + shell_tolerance;
        for (size_t i : bins->within(centers, p, search))
        {
            const double d = (centers[i] - p).norm();
            const std::pair<int, int>& id = images[i];
            if (!distances.count(id) || d < distances[id]) distances[id] = d;
        }
        std::vector<Pair> neighbors;
        for (const std::pair<const std::pair<int, int>, double>& it : distances)
            neighbors.push_back({it.first.first, it.first.second, it.second});
        return neighbors;
    }

    // Merge periodic aliases as 1 - product(1-s). Each image contributes
    // its own separation to strain, including at a minimum-image tie.
    std::vector<Window> windows(const Point& p, const std::vector<Pair>& pairs,
                                double radius, double width) const
    {
        std::map<std::pair<int, int>, Window> by_cell;
        const double search = radius + shell_tolerance;
        for (size_t i : bins->within(centers, p, search))
        {
            const Point separation = centers[i] - p;
            const double r = separation.norm();
            const Switch s = cutoff_window(r, radius, width);
            Point force;
            if (s.slope) force = separation*(-s.slope/r);
            by_cell[images[i]].merge(s.value,force,separation);
        }
        std::vector<Window> ordered;
        for (const Pair& pair : pairs)
            ordered.emplace_back(std::move(by_cell.at({pair.atom, pair.cell})));
        return ordered;
    }
};

}
}
#endif
