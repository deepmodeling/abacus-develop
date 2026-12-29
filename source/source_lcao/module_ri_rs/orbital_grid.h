#ifndef ABACUS_RIRS_ORBITAL_GRID_H
#define ABACUS_RIRS_ORBITAL_GRID_H
#include "gpu.h"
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
struct OrbitalBasis
{
    Buffer radial;
    Buffer shells;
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
        upload_records(shells,descriptors);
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
class OrbitalGrid
{
    const OrbitalBasis& basis;
    const FinePoints& points;
    Buffer cloud;
    Buffer centers;
    int images;
    int rows;
    OrbitalImage origin;

  public:
    std::vector<int> columns;
    OrbitalGrid(const OrbitalBasis& orbitals, const FinePoints& samples, const Geometry& g,
                const Mesh& mesh, const ImageCells& bins, int owner);
    Row values() const;
    void forces(const Row& bar, Row& gradient, Row& rotation, int nat, bool rotate) const;

    /// XW times the sampled orbitals and a spherical projection, or their transpose.
    Row project(const Row& xb, int n, const std::vector<ShellNode>& offsets, const Row& angles,
                const Row* seed, Row& gradient, Row& rotation, double* weights, int nat) const;
};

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
