#ifndef ABACUS_RIRS_ORBITAL_GRID_H
#define ABACUS_RIRS_ORBITAL_GRID_H
#include <map>
#include "partition.h"
#include "radial_green.h"

namespace rirs
{
namespace sparse
{
struct RadialOrbital
{
    double cutoff;
    double step;
    int l;
    int start;
};

/// One Hermite table per radial orbital, shared by all its magnetic substates.
template<class Device>
struct OrbitalBasis
{
    typename Device::Buffer radial;
    typename Device::template Records<RadialOrbital> shells;
    std::vector<int> start{0};

    template<class Basis>
    explicit OrbitalBasis(const Basis& basis)
    {
        Row table;
        std::vector<RadialOrbital> descriptors;
        for (const typename Basis::value_type& species : basis)
        {
            if (species.size() > 6) throw std::invalid_argument("RI-RS supports NAOs through l=5");
            for (size_t l = 0; l < species.size(); ++l)
                for (const typename Basis::value_type::value_type::value_type& orbital : species[l])
                {
                    const int offset = dimension(table.size());
                    descriptors.push_back({orbital->getRcut(),orbital->getDruniform(),int(l),offset});
                    for (int i = 0; i < orbital->getNruniform(); ++i)
                    {
                        table.push_back(orbital->getPsiuniform()[i]);
                        table.push_back(orbital->getDpsiuniform()[i]);
                    }
                }
            start.push_back(descriptors.size());
        }
        radial.load(table);
        shells.load(descriptors);
    }
};

struct OrbitalImage
{
    double x;
    double y;
    double z;
    double radius;
    int atom;
    int column;
    int begin;
    int end;
};

/// One translated cloud, using exactly the same image mask in both sweeps.
template<class Device>
class OrbitalGrid
{
    const OrbitalBasis<Device>& basis;
    const FinePoints& points;
    typename Device::template Records<ShellPoint> cloud;
    typename Device::template Records<OrbitalImage> centers;
    std::vector<int> intersecting(const std::vector<OrbitalImage>& candidates);
    int images;
    int rows;
    OrbitalImage origin;

  public:
    std::vector<int> columns;
    OrbitalGrid(const OrbitalBasis<Device>& orbitals, const FinePoints& samples, const Geometry& g,
                const Mesh& mesh, const ImageCells& bins, int owner);
    Row values() const;
    void forces(const Row& bar, Row& gradient, Row& rotation, int nat, bool rotate) const;

    /// XW times the sampled orbitals and a spherical projection, or their transpose.
    Row project(const Row& xb, int n, const std::vector<ShellNode>& offsets, const Row& angles,
                const Row* seed, Row& gradient, Row& rotation, double* weights, int nat) const;
};

template<class Device>
OrbitalGrid<Device>::OrbitalGrid(const OrbitalBasis<Device>& orbitals, const FinePoints& samples, const Geometry& g,
                         const Mesh& mesh, const ImageCells& bins, int owner)
    : basis(orbitals), points(samples)
{
    rows = dimension(points.size());
    const Point center = g.centers[g.origins[owner]];
    origin = {center.x,center.y,center.z,0.,owner,0,0,0};
    std::vector<OrbitalImage> candidates;
    const double reach = 2.*g.grid_radius;
    for (size_t j : bins.within(g.centers,center,reach))
    {
        const int b = g.images[j].first;
        const int t = g.type[b];
        const int cell = mesh.index(g.images[j].second);
        const int label = cell*g.ao.back()+g.ao[b];
        const Point s = g.centers[j];
        candidates.push_back({s.x,s.y,s.z,g.ao_radius[t],b,label,basis.start[t],basis.start[t+1]});
    }
    const int count = dimension(candidates.size());
    const std::vector<int> hit = intersecting(candidates);
    std::map<int,int> widths;
    std::vector<OrbitalImage> selected;
    for (int i = 0; i < count; ++i)
        if (hit[i])
        {
            selected.push_back(candidates[i]);
            widths[candidates[i].column] = g.width(candidates[i].atom);
        }
    for (std::map<int,int>::value_type& block : widths)
    {
        const int width = block.second;
        block.second = dimension(columns.size());
        for (int i = 0; i < width; ++i) columns.push_back(block.first+i);
    }
    for (OrbitalImage& s : selected) s.column = widths.at(s.column);
    images = dimension(selected.size());
    centers.load(selected);
}

inline FinePoints local_points(const Geometry& g, const Points& points, int alpha, int a)
{
    FinePoints local;
    for (int i = alpha*g.ao[a]; i < alpha*g.ao[a+1]; ++i)
    {
        const Point& p = points[i];
        local.push_back({p.x,p.y,p.z,1.,0});
    }
    return local;
}
}
}
#endif
