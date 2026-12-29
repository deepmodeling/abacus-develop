#ifndef ABACUS_RIRS_STATIC_QUADRATURE_H
#define ABACUS_RIRS_STATIC_QUADRATURE_H
#include "sparse_density.h"
#include "orbital_grid.h"
#include "shell_green.h"
#include "source_base/parallel_shared_memory.h"

namespace rirs
{
namespace sparse
{
/// Rigid atom grids with local, overlapping partition weights. All radii, angular
/// rules and equivalent point offsets are fixed in the material frame.
struct AtomicGrid
{
    Geometry geometry;
    const Mesh& mesh;
    OrbitalBasis orbitals;
    std::vector<FinePoints> points;
    std::vector<Row> angles;
    std::vector<std::vector<ShellNode>> offsets;
    std::vector<Row> factor;
    std::vector<Row> z;
    std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> shared;
    ShellGreen green;
    EquivalentShells equivalent;
    Partition rule;
    double inner;
    double cutoff;
    ModuleBase::Matrix3 dual;

    template<class Basis>
    AtomicGrid(const Geometry& g, const Mesh& cells, const Basis& basis, const StaticOptions& options, double omega,
               int rank, int ranks, MPI_Comm comm)
        : geometry(g), mesh(cells), orbitals(basis), equivalent(options.far_order,options.boundary)
    {
        if (!(g.grid_radius > 0.) || !(omega > 0.)) throw std::invalid_argument("Invalid radial HSE range");
        constexpr double transition = 1.;
        inner = options.boundary;
        constexpr double screened_tail = 4.4;
        cutoff = screened_tail/omega+2.*g.grid_radius;
        dual = g.lattice.Inverse().Transpose();
        rule = options.partition;
        const double step = options.radial_step;
        const int nr = std::ceil(g.grid_radius/step);
        constexpr double interpolation_step = .02;
        const int samples = 2+int((inner+transition+g.grid_radius)/interpolation_step);
        if (!(options.gamma > omega)) throw std::invalid_argument("HSE split needs gamma > omega");
        const RadialGreen radial{nr,options.multipoles,samples,step,interpolation_step,omega,options.gamma};
        const int atoms = dimension(g.type.size());
        const Row coefficients = radial_coefficients(radial);
        green.prepare(radial,coefficients,atoms);
        points.resize(atoms);
        angles.resize(atoms);
        offsets.resize(atoms);
        factor.resize(atoms);
        z.resize(atoms);
        const Row occupancy = sample_shells(options,nr,rank,ranks,comm);
        place_charges(radial,options,occupancy);
        if (!rank) report(radial,occupancy);
    }

    Row sample_shells(const StaticOptions& options, int nr, int rank, int ranks, MPI_Comm comm)
    {
        const Geometry& g = geometry;
        const int atoms = dimension(g.type.size());
        const double step = options.radial_step;
        const int floor = angular_size_for_order(options.multipoles);
        const int minimum = std::max(floor,options.inner_rule);
        ModuleBase::Lebedev_laikov_grid inner_grid(minimum);
        ModuleBase::Lebedev_laikov_grid full_grid(options.angular);
        inner_grid.generate_grid_points();
        full_grid.generate_grid_points();
        Row occupancy(size_t(nr+1)*atoms);
        std::vector<FinePoints> templates(g.ao_radius.size());
        for (int a = rank; a < atoms; a += ranks)
        {
            const int type = g.type[a];
            FinePoints& cloud = templates[type];
            if (cloud.empty())
            {
                for (int i = 0; i < nr; ++i)
                {
                    const double r = (i+.5)*step;
                    const double u = r/g.ao_radius[type];
                    const ModuleBase::Lebedev_laikov_grid& sphere = u < .15 ? inner_grid : full_grid;
                    for (int j = 0; j < sphere.degree; ++j)
                    {
                        const Point v = r*sphere.get_grid_coor()[j];
                        const double measure = step*r*r*sphere.get_weight()[j];
                        cloud.push_back({v.x,v.y,v.z,measure,i});
                    }
                }
            }
            const Point origin = g.centers[g.origins[a]];
            points[a] = cloud;
            for (ShellPoint& p : points[a])
            {
                p.x += origin.x;
                p.y += origin.y;
                p.z += origin.z;
            }
            const PartitionSites sites(g,a,origin,rule);
            partition_weights(sites,points[a]);
            for (const ShellPoint& p : points[a])
            {
                occupancy[a*(nr+1)+p.shell] += 1.;
                occupancy[a*(nr+1)+nr] += p.measure;
            }
        }
        if (ranks > 1) sum_matrix(occupancy.data(),occupancy.size(),comm);
        return occupancy;
    }

    void place_charges(const RadialGreen& radial, const StaticOptions& options, const Row& occupancy)
    {
        const int atoms = dimension(offsets.size());
        const int nr = radial.shells;
        const int rules[] = {6,6,14,26,38,50,74,86,110,146,170,194};
        for (int a = 0; a < atoms; ++a)
        {
            const double radius = geometry.ao_radius[geometry.type[a]];
            for (int i = 0; i < nr; ++i)
            {
                if (!occupancy[a*(nr+1)+i]) continue;
                const double r = (i+.5)*radial.step;
                const double u = r/radius;
                const int order = options.shell_order(u);
                const int count = rules[order];
                ModuleBase::Lebedev_laikov_grid sphere(count);
                sphere.generate_grid_points();
                for (int j = 0; j < count; ++j)
                {
                    const Point v = r*sphere.get_grid_coor()[j];
                    offsets[a].push_back({v.x,v.y,v.z,i,order});
                    if (!points[a].empty()) angles[a].push_back(sphere.get_weight()[j]/(4.*M_PI));
                }
            }
        }
    }

    void report(const RadialGreen& g, const Row& occupancy) const
    {
        size_t projected = 0;
        for (const std::vector<ShellNode>& cloud : offsets) projected += cloud.size();
        size_t sites = 0;
        size_t peak = 0;
        double volume = 0.;
        const int n = g.shells;
        for (size_t first = 0; first < occupancy.size(); first += n+1)
        {
            size_t count = 0;
            for (int i = 0; i < n; ++i) count += size_t(occupancy[first+i]);
            sites += count;
            peak = std::max(peak,count);
            volume += occupancy[first+n];
        }
        std::printf("ATOMIC_GRID points=%zu peak=%zu projected=%zu equivalent=%zu volume=%.10g dr=%.6g lmax=%d gamma=%.8g\n",
                    sites,peak,projected,equivalent.nodes.size(),volume,g.step,g.order,g.gamma);
    }

    /// Sum the physical images of a cyclic label. The SSF range split and
    /// outer taper are both differentiated with respect to the full bond.
    std::vector<Separation> images(int c, int d, int t, bool far) const
    {
        const Geometry& g = geometry;
        const Point delta = g.centers[g.origins[d]]-g.centers[g.origins[c]];
        const Point f = delta*dual.Transpose();
        const CellIndex& cell = mesh.cells[t];
        const CellIndex& period = mesh.period;
        constexpr double transition = 1.;
        const double range = far ? cutoff : inner+transition;
        CellIndex lo;
        CellIndex hi;
        for (int i = 0; i < 3; ++i)
        {
            Point axis;
            axis[i] = 1.;
            const double half = range*(axis*dual).norm();
            lo[i] = std::ceil((-half-f[i]-cell[i])/period[i]);
            hi[i] = std::floor((half-f[i]-cell[i])/period[i]);
        }
        std::vector<Separation> list;
        for (int i = lo[0]; i <= hi[0]; ++i)
            for (int j = lo[1]; j <= hi[1]; ++j)
                for (int k = lo[2]; k <= hi[2]; ++k)
                {
                    const Point n(i*period[0]+cell[0],j*period[1]+cell[1],k*period[2]+cell[2]);
                    const Point v = delta+n*g.lattice;
                    const double r = v.norm();
                    if (r >= range || (far && r <= inner)) continue;
                    const Switch s = cutoff_window(r,inner+transition,transition);
                    const Switch tail = cutoff_window(r,cutoff,transition);
                    const double value = far ? (1.-s.value)*tail.value : s.value;
                    const double slope = far ? (1.-s.value)*tail.slope-s.slope*tail.value : s.slope;
                    const double gradient = r > 0. ? slope/r : 0.;
                    list.push_back({v.x,v.y,v.z,value,gradient});
                }
        return list;
    }

    Row fit(const ImageCells& bins, const Samples& s, int a, Weights& weights,
            const Row& scale, double ridge, GPU& gpu)
    {
        const OrbitalGrid fine(orbitals,points[a],geometry,mesh,bins,a);
        const Row xw = weights.weighted(s,fine.columns,gpu);
        gpu.clear();
        Row unused;
        Row harmonics = fine.project(xw,s.rows,offsets[a],angles[a],nullptr,unused,unused,nullptr,0);
        const Row local = weights.weighted(s, s.columns, gpu);
        const int width = dimension(s.columns.size());
        Row kernel = gpu.multiply(s.rows, s.rows, width, local, s.phi, true);
        const int p = dimension(offsets[a].size());
        gpu.clear();
        return solve_cached(std::move(kernel),std::move(harmonics),scale,p,ridge,factor[a]);
    }

    /// On a single node each owner publishes its disjoint fit directly.
    /// Across nodes the same communicator assembles one complete copy per node.
    void publish(const std::vector<Row>& scales, int rank, int ranks, MPI_Comm comm)
    {
        std::vector<size_t> begin{0};
        for (size_t a = 0; a < z.size(); ++a)
            begin.push_back(begin.back()+scales[a].size()*offsets[a].size());
        const Parallel_Common::SharedMemoryContext context(comm);
        shared = context.build_parallel(begin.back(),z.size(),[&](double* ptr, int local, int size) {
            for (size_t a = 0; a < z.size(); ++a)
            {
                const size_t count = begin[a+1]-begin[a];
                if (ranks > size)
                {
                    z[a].resize(count);
                    sum_matrix(z[a].data(),count,comm);
                }
                if (!ptr) continue;
                const bool owner = ranks == size ? a%ranks == size_t(rank) : a%size == size_t(local);
                if (owner) std::copy(z[a].begin(),z[a].end(),ptr+begin[a]);
                if (a%ranks != size_t(rank)) Row().swap(z[a]);
            }
        });
        for (size_t a = 0; a < z.size(); ++a)
        {
            const int n = dimension(scales[a].size());
            const Row transform = equivalent.projection(offsets[a]);
            const double* solution = shared ? shared->data()+begin[a] : z[a].data();
            green.load(a,n,solution,offsets[a],transform,equivalent.nodes);
        }
    }
};
}
}
#endif
