#ifndef ABACUS_RIRS_ORBITAL_GRID_H
#define ABACUS_RIRS_ORBITAL_GRID_H
#include <map>
#include "partition.h"
#include "radial_green.h"

namespace rirs
{
namespace sparse
{
constexpr int max_nao_l = 5;
constexpr int max_nao_ylm = (max_nao_l+1)*(max_nao_l+1);
constexpr int max_grad_ylm = 3*max_nao_ylm;
constexpr int rot_components = 9;
constexpr double grad_origin_tol = 1.e-9; // bohr
constexpr bool fixed_grid = false;
constexpr bool rotating_grid = true;

struct RadialNao
{
    double cutoff;
    double step;
    int l;
    int radial_offset;
};

/// One Hermite table per radial orbital, shared by all its magnetic substates.
template<class Device>
struct NaoTable
{
    typename Device::Buffer radial;
    typename Device::template Records<RadialNao> shells;
    std::vector<int> shell_offsets{0};

    template<class NaoShells>
    explicit NaoTable(const NaoShells& basis)
    {
        RealArray table;
        std::vector<RadialNao> descriptors;
        for (const typename NaoShells::value_type& species : basis)
        {
            if (species.size() > max_nao_l+1) throw std::invalid_argument("RI-RS supports NAOs through l=5");
            for (size_t l = 0; l < species.size(); ++l)
                for (const typename NaoShells::value_type::value_type::value_type& orbital : species[l])
                {
                    const int offset = dimension(table.size());
                    const RadialNao shell{orbital->getRcut(), orbital->getDruniform(), int(l), offset};
                    descriptors.push_back(shell);
                    const double* psi = orbital->getPsiuniform();
                    const double* dpsi_dr = orbital->getDpsiuniform();
                    for (int i = 0; i < orbital->getNruniform(); ++i)
                    {
                        table.push_back(psi[i]);
                        table.push_back(dpsi_dr[i]);
                    }
                }
            const int shell_end = dimension(descriptors.size());
            shell_offsets.push_back(shell_end);
        }
        radial.load(table);
        shells.load(descriptors);
    }
};

struct NaoImage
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

/// One translated quadrature grid, using exactly the same image mask in both sweeps.
template<class Device>
class NaoGrid
{
    const NaoTable<Device>& basis;
    const QuadPoints& points;
    typename Device::template Records<QuadPoint> quad_pts;
    typename Device::template Records<NaoImage> centers;
    std::vector<int> find_ao_images(const std::vector<NaoImage>& candidates);
    int images;
    int npts;
    NaoImage origin;

  public:
    std::vector<int> columns;
    NaoGrid(const NaoTable<Device>& orbitals, const QuadPoints& samples, const AtomGeometry& geom,
                const BvkMesh& mesh, const ImageBins& bins, int owner);
    RealArray nao_values() const;
    void nao_forces(const RealArray& bar, RealArray& gradient, RealArray& rotation, int nat, bool rotate_grid) const;

    /// XW times the sampled orbitals and a spherical projection, or their transpose.
    RealArray project_nao(const RealArray& xb, int n, const std::vector<ShellNode>& offsets, const RealArray& angles,
                const RealArray* seed, RealArray& gradient, RealArray& rotation, double* weights, int nat) const;
};

template<class Device>
NaoGrid<Device>::NaoGrid(const NaoTable<Device>& orbitals, const QuadPoints& samples, const AtomGeometry& geom,
                         const BvkMesh& mesh, const ImageBins& bins, int owner)
    : basis(orbitals), points(samples)
{
    npts = dimension(points.size());
    const Vec3d center = geom.centers[geom.origins[owner]];
    origin = {center.x,center.y,center.z,0.,owner,0,0,0};
    std::vector<NaoImage> candidates;
    const double reach = 2.*geom.grid_radius;
    for (size_t j : bins.within(geom.centers,center,reach))
    {
        const int jat = geom.images[j].first;
        const int species_id = geom.type[jat];
        const int cell = mesh.index(geom.images[j].second);
        const int label = cell*geom.ao.back()+geom.ao[jat];
        const Vec3d image = geom.centers[j];
        const NaoImage nao_site{image.x, image.y, image.z, geom.ao_radius[species_id], jat, label,
                                basis.shell_offsets[species_id], basis.shell_offsets[species_id+1]};
        candidates.push_back(nao_site);
    }
    const int count = dimension(candidates.size());
    const std::vector<int> hit = find_ao_images(candidates);
    std::map<int,int> widths;
    std::vector<NaoImage> selected;
    for (int i = 0; i < count; ++i)
        if (hit[i])
        {
            selected.push_back(candidates[i]);
            widths[candidates[i].column] = geom.width(candidates[i].atom);
        }
    for (std::map<int,int>::value_type& block : widths)
    {
        const int width = block.second;
        block.second = dimension(columns.size());
        for (int i = 0; i < width; ++i)
        {
            const int ao_index = block.first+i;
            columns.push_back(ao_index);
        }
    }
    for (NaoImage& image : selected) image.column = widths.at(image.column);
    images = dimension(selected.size());
    centers.load(selected);
}

inline QuadPoints atom_points(const AtomGeometry& geom, const Vec3List& points, int alpha, int iat)
{
    QuadPoints local;
    for (int i = alpha*geom.ao[iat]; i < alpha*geom.ao[iat+1]; ++i)
    {
        const Vec3d& fit_pt = points[i];
        local.push_back({fit_pt.x,fit_pt.y,fit_pt.z,1.,0});
    }
    return local;
}
}
}
#endif
