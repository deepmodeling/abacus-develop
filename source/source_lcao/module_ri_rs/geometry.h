#ifndef ABACUS_RIRS_GEOMETRY_H
#define ABACUS_RIRS_GEOMETRY_H
#include "atomic_grid.h"
#include <complex>
#include "precision.h"
#include "source_base/matrix3.h"
#include "source_basis/module_ao/orb_read.h"

namespace rirs
{
// Bin explicit lattice images in Cartesian space. Sorting the short query
// result preserves the tie breaking of orbital selection at cell faces.
class ImageBins
{
    using ImageBin = std::array<int, 3>;
    struct ImageBinHash
    {
        size_t operator()(const ImageBin& bin) const
        {
            constexpr size_t prime_x = 73856093u;
            constexpr size_t prime_y = 19349663u;
            constexpr size_t prime_z = 83492791u;
            return size_t(bin[0]) * prime_x ^ size_t(bin[1]) * prime_y ^ size_t(bin[2]) * prime_z;
        }
    };
    using Buckets = std::unordered_map<ImageBin, std::vector<size_t>, ImageBinHash>;
    Buckets buckets;
    double width;

    ImageBin image_bin(const Vec3d& point) const
    {
        ImageBin bin;
        for (int axis = 0; axis < 3; ++axis)
        {
            const double coordinate = point[axis] / width;
            const double x = std::floor(coordinate);
            if (!(x > INT_MIN && x < INT_MAX)) throw std::out_of_range("RI-RS image bin");
            bin[axis] = static_cast<int>(x);
        }
        return bin;
    }

  public:
    ImageBins(const Vec3List& sites, double spacing) : width(spacing)
    {
        for (size_t i = 0; i < sites.size(); ++i)
        {
            const ImageBin bin = image_bin(sites[i]);
            buckets[bin].push_back(i);
        }
    }

    /// Return matching image indices in lattice order, including boundary ties.
    std::vector<size_t> within(const Vec3List& sites, const Vec3d& point, double radius) const
    {
        std::vector<size_t> images;
        const Vec3d span(radius, radius, radius);
        const Vec3d lower = point - span;
        const Vec3d upper = point + span;
        const ImageBin first = image_bin(lower);
        const ImageBin last = image_bin(upper);
        for (int i = first[0]; i <= last[0]; ++i)
            for (int j = first[1]; j <= last[1]; ++j)
                for (int k = first[2]; k <= last[2]; ++k)
                {
                    const ImageBin bin = {i, j, k};
                    const Buckets::const_iterator it = buckets.find(bin);
                    if (it == buckets.end()) continue;
                    for (size_t id : it->second)
                        if ((sites[id]-point).norm() <= radius) images.push_back(id);
                }
        std::sort(images.begin(), images.end());
        return images;
    }
};

using Complex = std::complex<double>;
using CellIndex = std::array<int,3>;

/// Born-von Karman images corresponding to a Gamma-centred regular k mesh.
struct BvkMesh
{
    CellIndex period;
    std::vector<CellIndex> cells;
    int count;

    explicit BvkMesh(const CellIndex& dims) : period(dims)
    {
        const size_t plane = checked_product(period[0],period[1]);
        const size_t total = checked_product(plane,period[2]);
        count = dimension(total);
        for (int i = 0; i < period[0]; ++i)
            for (int j = 0; j < period[1]; ++j)
                for (int k = 0; k < period[2]; ++k)
                {
                    CellIndex image{i,j,k};
                    for (int axis = 0; axis < 3; ++axis)
                        if (2*image[axis] >= period[axis]) image[axis] -= period[axis];
                    cells.push_back(image);
                }
    }

    int index(CellIndex r) const
    {
        int i=0;
        for (int j=0; j<3; ++j)
        {
            const int v=(r[j]%period[j]+period[j])%period[j];
            i=i*period[j]+v;
        }
        return i;
    }

    int difference(const CellIndex& cell_i, const CellIndex& cell_j) const
    {
        CellIndex r;
        for (int i=0; i<3; ++i) r[i]=cell_i[i]-cell_j[i];
        return index(r);
    }

    int opposite(int r) const { return difference(cells[0],cells[r]); }
};

/// Apply the infinitesimal polar rotation about the reference lattice.
inline double rot_deriv(const RealArray& moment, int i, int j)
{
    return .5*(moment[3*i+j]-moment[3*j+i]);
}

/// Estimate angular bandwidth across half the partition transition.
template<class Species>
int angular_order(const Species& basis, double& radius)
{
    int product = 0;
    double norm = 0.;
    double gradient = 0.;
    for (size_t l = 0; l < basis.size(); ++l)
        for (const typename Species::value_type::value_type& f : basis[l])
        {
            const double step = f->getDruniform();
            const double* psi = f->getPsiuniform();
            const double* slope = f->getDpsiuniform();
            const double cut = f->getRcut();
            radius = std::max(radius,cut);
            product = 2*l;
            for (int i = 1; i < f->getNruniform(); ++i)
            {
                const double r = i*step;
                if (r >= cut) break;
                const double weight = (2*l+1)*step*r*r;
                norm += weight*psi[i]*psi[i];
                gradient += weight*slope[i]*slope[i];
            }
        }
    if (!(norm > 0.)) throw std::invalid_argument("Empty RI-RS orbital density");
    // The angular gradient of Y_J has norm sqrt(J(J+1)), J <= 2 Lmax.
    const double bandwidth_sq = product*(product+1)*gradient/norm;
    const double bandwidth = std::sqrt(bandwidth_sq);
    const double modes = .5*partition_width*bandwidth;
    const double order = std::ceil(modes);
    return static_cast<int>(std::min<double>(sparse::max_multipoles,order));
}


/// Atom-centred AO support, with periodic images in Cartesian bohr.
struct AtomGeometry
{
    ModuleBase::Matrix3 lattice;
    RealArray ao_radius;
    std::vector<int> orders;
    double grid_radius;
    Vec3List centers;
    std::vector<AtomImage> images;
    std::vector<size_t> origins;
    std::vector<int> ao{0};
    std::vector<int> type;

    template<class Cell, class NaoShells>
    AtomGeometry(const Cell& cell, const NaoShells& basis)
    {
        lattice = cell.lat0 * cell.latvec;
        for (int iat = 0; iat < cell.nat; ++iat)
        {
            const int t = cell.iat2it[iat];
            type.push_back(t);
            const size_t next_ao = size_t(ao.back()) + cell.atoms[t].nw;
            const int end_ao = dimension(next_ao);
            ao.push_back(end_ao);
        }
        for (const typename NaoShells::value_type& species : basis)
        {
            double radius = 0.;
            const int order = angular_order(species,radius);
            ao_radius.push_back(radius);
            const int excess = order-sparse::normal_rule.multipoles;
            constexpr int no_extra = 0;
            const int extra = std::max(no_extra,excess);
            orders.push_back(extra);
        }
        grid_radius = *std::max_element(ao_radius.begin(), ao_radius.end());
        const double radius = 2*grid_radius;
        int extent[3];
        const ModuleBase::Matrix3 dual = lattice.Inverse().Transpose();
        // Wrapped fractional centres may differ by one more period.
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
                    const Vec3d shift = Vec3d(x, y, z) * cell.latvec;
                    for (int jat = 0; jat < cell.nat; ++jat)
                    {
                        const Vec3d position = cell.atoms[type[jat]].tau[cell.iat2ia[jat]] + shift;
                        const Vec3d center = cell.lat0 * position;
                        if (!x && !y && !z) origins.push_back(images.size());
                        images.push_back({jat, {x, y, z}});
                        centers.push_back(center);
                    }
                }
    }

    int width(int iat) const { return ao[iat+1] - ao[iat]; }
};

/// Sample once per species, then translate the fitted offsets to every nucleus.
template<class NaoShells>
Vec3List fit_sites(const AtomGeometry& geom, const NaoShells& basis, int alpha, int rank, int size, MPI_Comm comm)
{
    std::vector<Vec3List> shifts(basis.size());
    for (size_t t = 0; t < basis.size(); ++t)
    {
        const bool owner = t % size == size_t(rank);
        atomic::NaoShells shells;
        size_t count = 0;
        for (size_t l = 0; l < basis[t].size(); ++l)
            for (const typename NaoShells::value_type::value_type::value_type& orbital : basis[t][l])
            {
                count += (2*l+1)*alpha;
                if (!owner) continue;
                const double* begin = orbital->getPsi();
                const double* end = begin + orbital->getNr();
                constexpr int first_node = 0;
                const double dr = orbital->getRab(first_node);
                const atomic::NaoShell shell{int(l), dr, RealArray(begin, end)};
                shells.push_back(shell);
            }
        shifts[t] = atomic::share_atom_grid(shells, alpha, owner, count, comm);
    }

    const size_t count = checked_product(geom.ao.back(),alpha);
    const int total = dimension(count);
    Vec3List points(total);
    for (size_t iat = 0; iat < geom.type.size(); ++iat)
    {
        const Vec3d center = geom.centers[geom.origins[iat]];
        const Vec3List& local = shifts[geom.type[iat]];
        if (local.size() != size_t(alpha*geom.width(iat))) throw std::invalid_argument("Inconsistent AO count");
        for (size_t i = 0; i < local.size(); ++i) points[alpha*geom.ao[iat]+i] = center + local[i];
    }
    return points;
}
}
#endif
