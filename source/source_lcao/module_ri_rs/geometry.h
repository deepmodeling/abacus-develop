#ifndef ABACUS_RIRS_GEOMETRY_H
#define ABACUS_RIRS_GEOMETRY_H
#include "atomic_grid.h"
#include <complex>
#include <functional>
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

constexpr double partition_width = 2.5;

/// Largest AO cutoff in each species.
template<class Basis>
Row radial_extent(const Basis& basis)
{
    Row radii;
    for (const typename Basis::value_type& type : basis)
    {
        double radius = 0.;
        for (const typename Basis::value_type::value_type& shell : type)
            for (const typename Basis::value_type::value_type::value_type& f : shell)
            {
                const double cutoff = f->getRcut();
                radius = std::max(radius, cutoff);
            }
        radii.push_back(radius);
    }
    return radii;
}


/// Atom-centred AO support, with periodic images in Cartesian bohr.
struct Geometry
{
    ModuleBase::Matrix3 lattice;
    Row ao_radius;
    double grid_radius;
    double partition_radius;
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
        ao_radius = radial_extent(basis);
        grid_radius = *std::max_element(ao_radius.begin(), ao_radius.end());
        partition_radius = 2 * (grid_radius + partition_width);
        const double radius = partition_radius;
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

/// Use complete angular shells near a compact core, retaining the optimized radial quantiles.
inline void angular_shells(Points& offsets)
{
    // Prune both ends of the radial distribution. Repeat the valence rule
    // for as many complete shells as fit in the interpolation budget.
    constexpr int inner[] = {6,14,26,50};
    constexpr int valence = 86;
    constexpr int outer[] = {74,50,26,14,6};
    constexpr size_t tail = 74+50+26+14;
    Row radii;
    for (const Point& point : offsets) radii.push_back(point.norm());
    std::sort(radii.begin(),radii.end());
    size_t begin = 0;
    const std::function<void(int)> shell = [&](int order) {
        if (begin + order > offsets.size()) return;
        const double radius = radii[begin+order/2];
        ModuleBase::Lebedev_laikov_grid sphere(order);
        sphere.generate_grid_points();
        for (int j = 0; j < order; ++j) offsets[begin+j] = radius * sphere.get_grid_coor()[j];
        begin += order;
    };
    for (int order : inner) shell(order);
    while (begin + valence + tail <= offsets.size()) shell(valence);
    for (int order : outer) shell(order);
    // The tail may contain less than one valence shell.
    for (int order : outer)
        while (begin + order <= offsets.size()) shell(order);
}

/// Sample once per species, then translate the fitted offsets to every nucleus.
template<class Basis>
Points interpolate(const Geometry& g, const Basis& basis, int alpha, int rank, int size, MPI_Comm comm, const std::vector<bool>& compact)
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
        if (compact[t]) angular_shells(shifts[t]);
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
