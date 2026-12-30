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
class ImageCells
{
    using Bin = std::array<int, 3>;
    struct Hash
    {
        size_t operator()(const Bin& bin) const
        {
            return size_t(bin[0]) * 73856093u ^ size_t(bin[1]) * 19349663u ^ size_t(bin[2]) * 83492791u;
        }
    };
    using Buckets = std::unordered_map<Bin, std::vector<size_t>, Hash>;
    Buckets buckets;
    double width;

    Bin index(const Point& point) const
    {
        Bin bin;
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
    ImageCells(const Points& sites, double spacing) : width(spacing)
    {
        for (size_t i = 0; i < sites.size(); ++i)
        {
            const Bin bin = index(sites[i]);
            buckets[bin].push_back(i);
        }
    }

    /// Return matching image indices in lattice order, including boundary ties.
    std::vector<size_t> within(const Points& sites, const Point& point, double radius) const
    {
        std::vector<size_t> images;
        const Point span(radius, radius, radius);
        const Point lower = point - span;
        const Point upper = point + span;
        const Bin first = index(lower);
        const Bin last = index(upper);
        for (int i = first[0]; i <= last[0]; ++i)
            for (int j = first[1]; j <= last[1]; ++j)
                for (int k = first[2]; k <= last[2]; ++k)
                {
                    const Bin bin = {i, j, k};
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
struct Mesh
{
    CellIndex period;
    std::vector<CellIndex> cells;
    int count;

    explicit Mesh(const CellIndex& dims) : period(dims)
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

    int difference(const CellIndex& a, const CellIndex& b) const
    {
        CellIndex r;
        for (int i=0; i<3; ++i) r[i]=a[i]-b[i];
        return index(r);
    }

    int opposite(int r) const { return difference(cells[0],cells[r]); }
};

/// Apply the infinitesimal polar rotation about the reference lattice.
inline double spin_derivative(const Row& moment, int i, int j)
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
    const double bandwidth = std::sqrt(product*(product+1)*gradient/norm);
    const double order = std::ceil(.5*partition_width*bandwidth);
    return static_cast<int>(std::min<double>(sparse::max_multipoles,order));
}


/// Atom-centred AO support, with periodic images in Cartesian bohr.
struct Geometry
{
    ModuleBase::Matrix3 lattice;
    Row ao_radius;
    std::vector<int> orders;
    double grid_radius;
    Points centers;
    std::vector<Image> images;
    std::vector<size_t> origins;
    std::vector<int> ao{0};
    std::vector<int> type;

    template<class Cell, class Basis>
    Geometry(const Cell& cell, const Basis& basis)
    {
        lattice = cell.lat0 * cell.latvec;
        for (int a = 0; a < cell.nat; ++a)
        {
            const int t = cell.iat2it[a];
            type.push_back(t);
            const size_t next_ao = size_t(ao.back()) + cell.atoms[t].nw;
            const int end_ao = dimension(next_ao);
            ao.push_back(end_ao);
        }
        for (const typename Basis::value_type& species : basis)
        {
            double radius = 0.;
            const int order = angular_order(species,radius);
            ao_radius.push_back(radius);
            const int excess = order-sparse::normal_resolution.multipoles;
            const int extra = std::max(0,excess);
            orders.push_back(extra);
        }
        grid_radius = *std::max_element(ao_radius.begin(), ao_radius.end());
        const double radius = 2*grid_radius;
        int extent[3];
        const ModuleBase::Matrix3 dual = lattice.Inverse().Transpose();
        // Wrapped fractional centres may differ by one more period.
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
                    const Point shift = Point(x, y, z) * cell.latvec;
                    for (int b = 0; b < cell.nat; ++b)
                    {
                        const Point position = cell.atoms[type[b]].tau[cell.iat2ia[b]] + shift;
                        const Point center = cell.lat0 * position;
                        if (!x && !y && !z) origins.push_back(images.size());
                        images.push_back({b, {x, y, z}});
                        centers.push_back(center);
                    }
                }
    }

    int width(int a) const { return ao[a+1] - ao[a]; }
};

/// Sample once per species, then translate the fitted offsets to every nucleus.
template<class Basis>
Points interpolate(const Geometry& g, const Basis& basis, int alpha, int rank, int size, MPI_Comm comm)
{
    std::vector<Points> shifts(basis.size());
    for (size_t t = 0; t < basis.size(); ++t)
    {
        const bool owner = t % size == size_t(rank);
        atomic::Basis shells;
        size_t count = 0;
        for (size_t l = 0; l < basis[t].size(); ++l)
            for (const typename Basis::value_type::value_type::value_type& f : basis[t][l])
            {
                count += (2*l+1)*alpha;
                if (!owner) continue;
                const double* begin = f->getPsi();
                const double* end = begin + f->getNr();
                const atomic::Shell shell{int(l), f->getRab(0), Row(begin, end)};
                shells.push_back(shell);
            }
        shifts[t] = atomic::shared_grid(shells, alpha, owner, count, comm);
    }

    const size_t count = checked_product(g.ao.back(),alpha);
    const int total = dimension(count);
    Points points(total);
    for (size_t a = 0; a < g.type.size(); ++a)
    {
        const Point center = g.centers[g.origins[a]];
        const Points& local = shifts[g.type[a]];
        if (local.size() != size_t(alpha*g.width(a))) throw std::invalid_argument("Inconsistent AO count");
        for (size_t i = 0; i < local.size(); ++i) points[alpha*g.ao[a]+i] = center + local[i];
    }
    return points;
}
}
#endif
