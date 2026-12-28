#ifndef ABACUS_RIRS_SAMPLING_H
#define ABACUS_RIRS_SAMPLING_H

#include "atomic_grid.h"
#include "orbital_grid.h"
#include "quadrature.h"
#include <map>
#include "sampling_points.h"
#include "distribution.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/matrix.h"
#include "source_base/matrix3.h"
#include "source_base/timer.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rirs
{
// Each wave holds Cartesian q, then the radial harmonics and optionally
// their three derivatives. Columns store centre, l*pi/2, harmonic and site.
struct Potential;

struct PotentialData
{
    int channels=0;
    int stride=0;
    std::vector<double> waves;
    std::vector<double> columns;
    std::vector<double> correction;
};

// Width in bohr of the compact distance switch used for legacy partitions.
constexpr double partition_width = 2.5;

// Contract either values or their Cartesian derivatives with the AO columns.
template<class Basis>
void evaluate(const Basis& basis, Point delta, double* out, int stride, Point* gradient)
{
    const double r = delta.norm();
    const int nl = basis.size();
    const int harmonics = nl * nl;
    ModuleBase::matrix y(harmonics, 1);
    ModuleBase::matrix dx;
    ModuleBase::matrix dy;
    ModuleBase::matrix dz;
    if (gradient)
    {
        dx.create(harmonics, 1);
        dy.create(harmonics, 1);
        dz.create(harmonics, 1);
        ModuleBase::YlmReal::grad_Ylm_Real(harmonics, 1, &delta, y, dx, dy, dz);
    }
    else ModuleBase::YlmReal::Ylm_Real(harmonics, 1, &delta, y);

    for (int l = 0; l < nl; ++l)
        for (const typename Basis::value_type::value_type& orbital : basis[l])
        {
            double f = 0.;
            double df = 0.;
            if (r < orbital.getRcut())
            {
                const double h = orbital.getDruniform();
                const int j = r / h;
                const double t = r / h - j;
                const double* a = orbital.getPsiuniform() + j;
                const double* d = orbital.getDpsiuniform() + j;
                f = (1-t)*(1-t)*((1+2*t)*a[0]+h*t*d[0]) + t*t*((3-2*t)*a[1]+h*(t-1)*d[1]);
                df = 6*t*(1-t)*(a[1]-a[0])/h + (1-t)*(1-3*t)*d[0] + t*(3*t-2)*d[1];
            }
            for (int k = 0; k < 2*l+1; ++k)
            {
                const int j = l*l + k;
                if (gradient)
                {
                    const Point angular(dx(j, 0), dy(j, 0), dz(j, 0));
                    const double radial = r > 0. ? df * y(j, 0) / r : 0.;
                    *gradient += (f * angular + radial * delta) * (*out);
                }
                else *out += f * y(j, 0);
                out += stride;
            }
        }
}

template<class Basis>
void evaluate(const Basis& basis, Point delta, double* out, int stride)
{
    evaluate(basis, delta, out, stride, nullptr);
}

// The host and its own image have zero net force but still contribute strain.
inline void add_image_force(Row& forces, int nat, int a, int b, const Point& separation, const Point& grad)
{
    const size_t nf = size_t(3) * nat;
    for (int i = 0; i < 3; ++i)
    {
        forces[size_t(3) * b + i] += grad[i];
        forces[size_t(3) * a + i] -= grad[i];
        if (forces.size() > nf)
            for (int j = 0; j < 3; ++j)
                forces[nf + 3*i + j] += grad[i] * separation[j];
    }
}

// At fixed D, LCAO orbital stresses have antisymmetric rotational parts.
// Their cancellation in the sum requires the same upper triangle for every term.
template<class Ex>
void exchange_stress(Ex& ex, double* raw, double scale, int)
{
    for (int i = 0; i < 9; ++i) raw[i] *= scale;
    ex.stress_exx.create(3, 3);
    for (int i = 0; i < 3; ++i)
        for (int j = i; j < 3; ++j)
        {
            const double value = raw[3 * i + j];
            ex.stress_exx(i, j) = value;
            ex.stress_exx(j, i) = value;
        }
}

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
                const double cutoff = f.getRcut();
                radius = std::max(radius, cutoff);
            }
        radii.push_back(radius);
    }
    return radii;
}

// Real-space support, with atom-wise AO and auxiliary column boundaries.
struct Geometry
{
    ModuleBase::Matrix3 lattice;
    Row ao_radius;
    Row aux_radius;
    double grid_radius = 0.;
    double tail_width = 0.;
    double partition_radius = 0.;
    int extent[3] = {};
    bool rectangular = false;
    Points centers;
    std::vector<Image> images;
    std::vector<size_t> origins;
    std::vector<int> ao{0};
    std::vector<int> aux{0};
    std::vector<int> type;
    std::vector<std::string> species;

    template<class Cell, class CV>
    Geometry(const Cell& cell, CV& cv)
    {
        lattice = cell.lat0 * cell.latvec;
        rectangular = !(lattice.e12 || lattice.e13 || lattice.e21 || lattice.e23 || lattice.e31 || lattice.e32);
        for (int a = 0; a < cell.nat; ++a)
        {
            const int t = cell.iat2it[a];
            type.push_back(t);
            const size_t next_ao = size_t(ao.back()) + cell.atoms[t].nw;
            const size_t next_aux = size_t(aux.back()) + cv.get_index_abfs_size(t);
            const int end_ao = dimension(next_ao);
            const int end_aux = dimension(next_aux);
            ao.push_back(end_ao);
            aux.push_back(end_aux);
        }
    }

    template<class Cell, class CV, class Basis>
    Geometry(const Cell& cell, CV& cv, const Basis& basis, const Basis& auxiliary, double width)
        : Geometry(cell, cv)
    {
        tail_width = width;
        ao_radius = radial_extent(basis);
        aux_radius = radial_extent(auxiliary);
        for (int t = 0; t < cell.ntype; ++t) species.push_back(cell.atoms[t].label);
        grid_radius = *std::max_element(ao_radius.begin(), ao_radius.end());
        const double longest = *std::max_element(aux_radius.begin(), aux_radius.end());
        partition_radius = 2 * (grid_radius + partition_width);
        const double reach = grid_radius + longest;
        const double radius = std::max(partition_radius, reach);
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
    int naux(int a) const { return aux[a+1] - aux[a]; }

    template<class Orbitals>
    Points grid(int a, int alpha, int la, int lp, double radius, const Orbitals& orbitals,
                const ImageCells& cells, size_t origin, bool binned) const
    {
        const Point center = centers[origin];
        Points local;
        size_t index = 0;
        const double reach = 2 * radius;
        const std::vector<size_t> neighbors = cells.within(centers, center, reach);
        for (size_t i : neighbors)
        {
            if (i == origin) index = local.size();
            local.push_back(centers[i]);
        }
        const int nao = width(a);
        const size_t target_size = size_t(alpha) * nao;
        const int target = dimension(target_size);
        // The 2*radius search bounds the whole atomic pool. Linear fits also
        // restrict each candidate's Voronoi comparison to its own distance.
        std::unique_ptr<ImageCells> local_cells;
        if (binned) local_cells.reset(new ImageCells(local, 4.));
        for (int density = alpha; ; density *= 2)
        {
            const Points pool = candidates(center, nao, density, la, lp, radius);
            Points chosen = select(local, local_cells.get(), index, pool, target, [&](Point p, const std::vector<size_t>& cluster) -> Row {
                Row x;
                for (size_t i : cluster)
                {
                    const int b = images[neighbors[i]].first;
                    const size_t start = x.size();
                    const size_t end = start + width(b);
                    x.resize(end);
                    const Point delta = p - local[i];
                    double* values = x.data() + start;
                    evaluate(orbitals[type[b]], delta, values, 1);
                }
                return x;
            });
            if (!chosen.empty()) return chosen;
            if (density > 64) throw std::runtime_error("insufficient owned points after refinement");
        }
    }

    template<class Orbitals>
    Row samples(const Points& points, double cutoff, const Orbitals& orbitals) const
    {
        const int rows = dimension(points.size());
        const size_t count = size_t(rows) * ao.back();
        Row values(count);
        for (size_t i = 0; i < images.size(); ++i)
        {
            const int b = images[i].first;
            for (size_t j = 0; j < points.size(); ++j)
            {
                const Point delta = points[j] - centers[i];
                double* column = &values[ao[b] * points.size() + j];
                if (delta.norm() < cutoff) evaluate(orbitals[type[b]], delta, column, rows);
            }
        }
        return values;
    }
};

// Preserve Cartesian offsets as the cell deforms or an atom wraps. Retain the
// initial lattice as the reference for the reciprocal-space sphere.
// AO and auxiliary shells share the harmonic workspace on every sampling path.
// Validate all species before appending even the first atom's descriptors.
template<class Basis, class Aux>
void orbital_tables(const Basis& basis, const Aux* aux, const Geometry& g, const GridPlan& plan,
                    Row& tables, std::vector<size_t>& offsets, std::vector<int>& counts)
{
    constexpr size_t shell_limit = max_orbital_l + 1;
    for (const int type : g.type)
    {
        if (basis[type].size() > shell_limit || (aux && (*aux)[type].size() > shell_limit))
        {
            const std::string message = "RI-RS CUDA quadrature supports angular momentum l <= "
                                        + std::to_string(max_orbital_l);
            throw std::invalid_argument(message);
        }
    }

    // Radial knots are shared across atoms of one species. Each atom still
    // needs its own signed column numbers (AO >= 0, auxiliary < 0).
    std::map<int, std::vector<size_t>> samples;
    const int families = aux ? 2 : 1;
    for (size_t a = 0; a < g.type.size(); ++a)
    {
        const int type = g.type[a];
        std::vector<size_t>& radial = samples[type];
        size_t shell = 0;
        Row desc;
        for (int which = 0; which < families; ++which)
        {
            const bool auxiliary = which == 1;
            const typename Basis::value_type& shells = auxiliary ? (*aux)[type] : basis[type];
            int start = auxiliary ? g.aux[a] : g.ao[a];
            const int nl = static_cast<int>(shells.size());
            for (int l = 0; l < nl; ++l)
            {
                for (const typename Basis::value_type::value_type::value_type& f : shells[l])
                {
                    const double cutoff = f.getRcut();
                    const double spacing = f.getDruniform();
                    if (shell == radial.size())
                    {
                        radial.push_back(tables.size());
                        for (int i = 0; i < f.getNruniform(); ++i)
                        {
                            double value = f.getPsiuniform()[i];
                            double slope = f.getDpsiuniform()[i];
                            if (auxiliary && (plan.smooth_aux || g.tail_width))
                            {
                                const double gap = cutoff - i * spacing;
                                if (g.tail_width) taper_auxiliary(gap, g.tail_width, value, slope);
                                else smooth_auxiliary(gap, value, slope);
                            }
                            tables.insert(tables.end(), {value, slope});
                        }
                    }
                    const double column = auxiliary ? -1 - start : start;
                    const double index = radial[shell];
                    const double angular = l;
                    desc.insert(desc.end(), {cutoff, spacing, angular, index, column});
                    ++shell;
                    start += 2 * l + 1;
                }
            }
        }
        offsets.push_back(tables.size());
        const int count = desc.size() / 5;
        counts.push_back(count);
        tables.insert(tables.end(), desc.begin(), desc.end());
    }
}

struct ReferenceGrid
{
  private:
    bool atomic_grid = false;

  public:
    ReferenceGrid() = default;
    /// Keep the sampling rule with its cached atom-relative offsets.
    explicit ReferenceGrid(bool atomic) : atomic_grid(atomic) {}
    Points offsets;
    std::vector<int> first;
    std::vector<int> species;
    ModuleBase::Matrix3 lattice;

    Points translated(const Points& centers) const
    {
        Points points(offsets.size());
        for (size_t a = 0; a < centers.size(); ++a)
            for (int i = first[a]; i < first[a+1]; ++i)
                points[i] = centers[a] + offsets[i];
        return points;
    }

#ifdef __MPI
    template<class Basis>
    Points sample(const Geometry& g, const Basis& basis, int alpha, int lp, double cutoff,
                  int rank, int size, MPI_Comm comm)
    {
        return collect(g, basis, alpha, lp, cutoff, rank, size, comm, false);
    }

    /// Select the linear fit's pivots with distance-limited ownership searches.
    template<class Basis>
    Points sample_linear(const Geometry& g, const Basis& basis, int alpha, int lp, double cutoff,
                         int rank, int size, MPI_Comm comm)
    {
        ModuleBase::timer::Scope timer("ReferenceGrid", "sample_linear");
        return collect(g, basis, alpha, lp, cutoff, rank, size, comm, true);
    }

  private:
    template<class Basis>
    void generate_atomic(const Geometry& g, const Basis& basis, const std::vector<int>& boundaries,
                         int alpha, int rank, int size, MPI_Comm comm)
    {
        using Clock = std::chrono::steady_clock;
        const Clock::time_point start = Clock::now();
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
                    const double* begin = f.getPsi();
                    const double* end = begin + f.getNr();
                    const atomic::Shell shell{int(l), f.getRab(0), Row(begin, end)};
                    shells.push_back(shell);
                }
            shifts[t] = atomic::shared_grid(shells, alpha, owner, count, comm);
        }
        const double seconds = std::chrono::duration<double>(Clock::now()-start).count();
        offsets.resize(boundaries.back());
        for (size_t a = 0; a < g.type.size(); ++a)
        {
            const Points& points = shifts[g.type[a]];
            if (points.size() != size_t(boundaries[a+1]-boundaries[a]))
                throw std::invalid_argument("RI-RS atomic basis width");
            const Points::iterator first_point = offsets.begin() + boundaries[a];
            std::copy(points.begin(), points.end(), first_point);
        }
        if (!rank)
            std::printf("RI-RS atomic types=%zu points=%zu generate_s=%.9f\n", shifts.size(), offsets.size(), seconds);
    }

    template<class Basis>
    Points collect(const Geometry& g, const Basis& basis, int alpha, int lp, double cutoff,
                   int rank, int size, MPI_Comm comm, bool binned)
    {
        Points centers;
        for (size_t i : g.origins) centers.push_back(g.centers[i]);
        std::vector<int> boundaries = g.ao;
        for (int& i : boundaries)
        {
            const size_t count = size_t(i) * alpha;
            i = dimension(count);
        }
        if (first == boundaries && species == g.type) return translated(centers);
        if (atomic_grid)
        {
            generate_atomic(g, basis, boundaries, alpha, rank, size, comm);
            first.swap(boundaries);
            species = g.type;
            lattice = g.lattice;
            return translated(centers);
        }

        int la = 0;
        for (const typename Basis::value_type& orbitals : basis)
        {
            const int l = int(orbitals.size()) - 1;
            la = std::max(la, l);
        }
        Points displacements(boundaries.back());
        const ImageCells cells(g.centers, cutoff);
        for (size_t a = rank; a < centers.size(); a += size)
        {
            const Points samples = g.grid(a, alpha, la, lp, cutoff, basis, cells, g.origins[a], binned);
            for (size_t i = 0; i < samples.size(); ++i)
                displacements[boundaries[a] + i] = samples[i] - centers[a];
        }
        static_assert(sizeof(Point) == 3 * sizeof(double), "packed offsets");
        double* buffer = reinterpret_cast<double*>(displacements.data());
        const size_t count = size_t(3) * displacements.size();
        sum_matrix(buffer, count, comm);
        offsets.swap(displacements);
        first.swap(boundaries);
        species = g.type;
        lattice = g.lattice;
        return translated(centers);
    }
#endif
};
} // namespace rirs
#endif
