#ifndef ABACUS_RIRS_STATIC_QUADRATURE_H
#define ABACUS_RIRS_STATIC_QUADRATURE_H
#include "sparse_density.h"
#include "orbital_grid.h"
#include "shell_green.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_shared_memory.h"

namespace rirs
{
namespace sparse
{
/// Match Morton-ordered atoms to the original per-species rank quotas.
inline std::vector<int> atom_owners(const std::vector<int>& type, const Vec3List& fractional, int ranks)
{
    using Cells = std::vector<std::array<int,3>>;
    using Slots = std::vector<std::pair<int,int>>;
    constexpr int levels = 10; // Three bits per level fit in a signed int.
    const size_t count = type.size();
    const int atoms = dimension(count);
    Cells cells(count);
    Slots slots(count);
    for (int iat = 0; iat < atoms; ++iat)
    {
        const Vec3d& f = fractional[iat];
        std::array<int,3> cell;
        for (int axis = 0; axis < 3; ++axis)
        {
            double u = f[axis] - std::floor(f[axis]);
            if (u >= 1.) u = 0.; // A tiny negative coordinate can round to the upper endpoint.
            cell[axis] = static_cast<int>(u * (1 << levels));
        }
        int morton = 0;
        for (int bit = levels-1; bit >= 0; --bit)
            for (int coord : cell) morton = 2*morton + ((coord >> bit) & 1);
        cells[iat] = {{type[iat],morton,iat}};
        slots[iat] = {type[iat],iat % ranks};
    }
    const Cells::iterator first_cell = cells.begin();
    const Cells::iterator last_cell = cells.end();
    const Slots::iterator first_slot = slots.begin();
    const Slots::iterator last_slot = slots.end();
    std::sort(first_cell,last_cell);
    std::sort(first_slot,last_slot);
    std::vector<int> owners(atoms);
    for (int i = 0; i < atoms; ++i) owners[cells[i][2]] = slots[i].second;
    return owners;
}

/// Only the two endpoints participate. Keep the FP64 payload chunked for MPI.
inline void move_charge(double* charge, size_t count, int source, int dest, int rank, MPI_Comm comm)
{
    constexpr int charge_tag = 346;
    constexpr int components = 1;
    matrix_chunks(count, components, [charge,source,dest,rank,&comm](size_t first, int length) {
        double* chunk = charge + first;
        if (rank == source) Parallel_Common::send_data(chunk,length,dest,charge_tag,comm);
        else Parallel_Common::recv_data(chunk,length,source,charge_tag,comm,MPI_STATUS_IGNORE);
    });
}

/// Rigid atom grids with local, overlapping partition weights. All radii, angular
/// rules and equivalent point offsets are fixed in the material frame.
template<class Device>
struct AtomQuadrature
{
    static constexpr double transition = 1.; // Far-field transition width in bohr.
    AtomGeometry geometry;
    std::vector<int> owners;
    std::vector<int> local_atoms;
    const BvkMesh& mesh;
    NaoTable<Device> orbitals;
    std::vector<QuadPoints> points;
    std::vector<RealArray> angles;
    std::vector<std::vector<ShellNode>> offsets;
    std::vector<RealArray> factor;
    std::vector<RealArray> z;
    std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> shared;
    ShellGreen<Device> green;
    EquivShells equivalent;
    double inner;
    double cutoff;
    ModuleBase::Matrix3 dual;

    template<class NaoShells>
    AtomQuadrature(const AtomGeometry& geom, const BvkMesh& cells, const NaoShells& basis, const FitOptions& options, double omega,
               int rank, int ranks, MPI_Comm comm)
        : geometry(geom), mesh(cells), orbitals(basis), equivalent(options.far_order,options.boundary)
    {
        if (!(geom.grid_radius > 0.) || !(omega > 0.)) throw std::invalid_argument("Invalid radial HSE range");
        inner = options.boundary;
        // Within each retained block, converge the Green function sum over periodic
        // images. Two grid points can be up to two support radii closer than their centres.
        constexpr double screened_tail = 4.4;
        cutoff = screened_tail/omega+2.*geom.grid_radius;
        dual = geom.lattice.Inverse().Transpose();
        const double step = options.radial_step;
        const double radial_bins = geom.grid_radius/step;
        const int nr = std::ceil(radial_bins);
        constexpr double green_step = .02;
        const int samples = 2+int((inner+transition+geom.grid_radius)/green_step);
        if (!(options.gamma > omega)) throw std::invalid_argument("HSE split needs gamma > omega");
        const int highest = *std::max_element(geom.orders.begin(),geom.orders.end());
        const int limit = options.shell_limit(highest);
        const double two_inv_sqrtpi = erf_prefactor();
        const RadialGreen radial{nr,limit,samples,step,green_step,omega,options.gamma,two_inv_sqrtpi};
        const int atoms = dimension(geom.type.size());
        const ModuleBase::Matrix3 inverse = dual.Transpose();
        Vec3List fractional;
        for (size_t id : geom.origins)
        {
            const Vec3d f = geom.centers[id]*inverse;
            fractional.push_back(f);
        }
        owners = atom_owners(geom.type,fractional,ranks);
        for (int iat = 0; iat < atoms; ++iat)
            if (owners[iat] == rank) local_atoms.push_back(iat);
        const RealArray coefficients = radial_coeffs(radial);
        green.prepare(radial,coefficients,atoms);
        points.resize(atoms);
        angles.resize(atoms);
        offsets.resize(atoms);
        factor.resize(atoms);
        z.resize(atoms);
        const RealArray occupancy = sample_shells(options,nr,ranks,comm);
        place_charges(radial,options,occupancy);
        if (!rank) log_atom_grid(radial,occupancy);
    }

    RealArray sample_shells(const FitOptions& options, int nr, int ranks, MPI_Comm comm)
    {
        const AtomGeometry& geom = geometry;
        const int atoms = dimension(geom.type.size());
        const double step = options.radial_step;
        const size_t total = size_t(nr+1)*atoms;
        RealArray occupancy(total);
        QuadPoints cloud;
        // All species share the same atom-centred shell template.
        for (int i = 0; !local_atoms.empty() && i < nr; ++i)
        {
            const double r = (i+.5)*step;
            const int count = options.shell_points(r);
            ModuleBase::Lebedev_laikov_grid sphere(count);
            sphere.generate_grid_points();
            for (int j = 0; j < count; ++j)
            {
                const Vec3d v = r*sphere.get_grid_coor()[j];
                const double measure = step*r*r*sphere.get_weight()[j];
                cloud.push_back({v.x,v.y,v.z,measure,i});
            }
        }
        for (int iat : local_atoms)
        {
            const Vec3d origin = geom.centers[geom.origins[iat]];
            points[iat] = cloud;
            for (QuadPoint& p : points[iat])
            {
                p.x += origin.x;
                p.y += origin.y;
                p.z += origin.z;
            }
            const PartitionSites sites(geom,iat,origin);
            becke_weights<Device>(sites,points[iat]);
            for (const QuadPoint& p : points[iat])
            {
                occupancy[iat*(nr+1)+p.shell] += 1.;
                occupancy[iat*(nr+1)+nr] += p.quad_weight;
            }
        }
        if (ranks > 1) sum_matrix(occupancy.data(),occupancy.size(),comm);
        return occupancy;
    }

    /// Place charge nodes only on shells with surviving quadrature points.
    void place_charges(const RadialGreen& radial, const FitOptions& options, const RealArray& occupancy)
    {
        const int atoms = dimension(offsets.size());
        const int nr = radial.shells;
        for (int iat = 0; iat < atoms; ++iat)
        {
            for (int i = 0; i < nr; ++i)
            {
                if (!occupancy[iat*(nr+1)+i]) continue;
                const double r = (i+.5)*radial.step;
                const int species = geometry.type[iat];
                const int order = options.shell_order(r,geometry.orders[species]);
                const int count = lebedev_size(order);
                ModuleBase::Lebedev_laikov_grid sphere(count);
                sphere.generate_grid_points();
                for (int j = 0; j < count; ++j)
                {
                    const Vec3d v = r*sphere.get_grid_coor()[j];
                    offsets[iat].push_back({v.x,v.y,v.z,i,order});
                    if (points[iat].empty()) continue;
                    const double solid_angle = sphere.get_weight()[j]/ModuleBase::FOUR_PI;
                    angles[iat].push_back(solid_angle);
                }
            }
        }
    }

    void log_atom_grid(const RadialGreen& radial_grid, const RealArray& occupancy) const
    {
        size_t projected = 0;
        for (const std::vector<ShellNode>& cloud : offsets) projected += cloud.size();
        size_t sites = 0;
        size_t peak = 0;
        double volume = 0.;
        const int n = radial_grid.shells;
        for (size_t first = 0; first < occupancy.size(); first += n+1)
        {
            size_t count = 0;
            for (int i = 0; i < n; ++i) count += size_t(occupancy[first+i]);
            sites += count;
            peak = std::max(peak,count);
            volume += occupancy[first+n];
        }
        std::printf("ATOMIC_GRID points=%zu peak=%zu projected=%zu equivalent=%zu volume=%.10g dr=%.6g lmax=%d gamma=%.8g\n",
                    sites,peak,projected,equivalent.nodes.size(),volume,radial_grid.step,radial_grid.order,radial_grid.gamma);
    }

    /// Sum the physical images of a cyclic label. The SSF range split and
    /// outer taper are both differentiated with respect to the full bond.
    std::vector<Separation> images(int c, int d, int t, bool far) const
    {
        const AtomGeometry& geom = geometry;
        const Vec3d delta = geom.centers[geom.origins[d]]-geom.centers[geom.origins[c]];
        const Vec3d f = delta*dual.Transpose();
        const CellIndex& cell = mesh.cells[t];
        const CellIndex& period = mesh.period;
        const double outer = inner+transition;
        const double range = far ? cutoff : outer;
        CellIndex lo;
        CellIndex hi;
        for (int i = 0; i < 3; ++i)
        {
            Vec3d axis;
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
                    const int ix = i*period[0]+cell[0];
                    const int iy = j*period[1]+cell[1];
                    const int iz = k*period[2]+cell[2];
                    const Vec3d n(ix,iy,iz);
                    const Vec3d v = delta+n*geom.lattice;
                    const double r = v.norm();
                    if (r >= range) continue;
                    if (far && r <= inner) continue;
                    const Switch s = cutoff_window(r,outer,transition);
                    const Switch tail = cutoff_window(r,cutoff,transition);
                    const double value = far ? (1.-s.value)*tail.value : s.value;
                    const double slope = far ? (1.-s.value)*tail.slope-s.slope*tail.value : s.slope;
                    const double gradient = r > 0. ? slope/r : 0.;
                    list.push_back({v.x,v.y,v.z,value,gradient});
                }
        return list;
    }

    RealArray fit(const ImageBins& bins, const AoSamples& s, int iat, DmWeights& weights,
            const RealArray& scale, double ridge, typename Device::Matrices& matrices)
    {
        const NaoGrid<Device> fine(orbitals,points[iat],geometry,mesh,bins,iat);
        const RealArray xw = weights.weighted(s,fine.columns,matrices);
        matrices.clear();
        RealArray unused;
        constexpr int no_forces = 0;
        constexpr bool trans_right = true;
        RealArray harmonics = fine.project_nao(xw,s.rows,offsets[iat],angles[iat],nullptr,unused,unused,nullptr,no_forces);
        const RealArray local = weights.weighted(s, s.columns, matrices);
        const int width = dimension(s.columns.size());
        RealArray kernel = matrices.multiply(s.rows, s.rows, width, local, s.phi, trans_right);
        const int p = dimension(offsets[iat].size());
        matrices.clear();
        return fit_gram<Device>(std::move(kernel),std::move(harmonics),scale,p,ridge,factor[iat]);
    }

    /// Match the remaining density collectives on ranks with fewer fitted atoms.
    void finish_batches(DmWeights& weights, int ranks) const
    {
        for (size_t slot = local_atoms.size(); slot*ranks < owners.size(); ++slot) weights.idle();
    }

    struct ShareCharges
    {
        std::vector<RealArray>& coeffs;
        const std::vector<size_t>& starts;
        const std::vector<int>& owners;
        int rank;
        int ranks;
        MPI_Comm comm;

        void operator()(double* ptr, int local, int size) const
        {
            const int peers = ranks > size ? ranks : 0;
            std::vector<int> slot(peers);
            std::vector<int> width(peers);
            if (peers)
            {
                const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("charges",comm);
                int* slots = slot.data();
                int* widths = width.data();
                Parallel::allgather_int(local,slots,world);
                Parallel::allgather_int(size,widths,world);
            }
            for (size_t iat = 0; iat < coeffs.size(); ++iat)
            {
                const int owner = owners[iat];
                RealArray& charge = coeffs[iat];
                // Exactly one writer per node, even with interleaved ranks or unequal node sizes.
                const size_t count = starts[iat+1] - starts[iat];
                if (rank != owner)
                {
                    if (!peers) continue;
                    const int writer = slot[owner] % size;
                    if (local != writer) continue;
                    // Keep MPI receives off the shared mapping used for later GPU uploads.
                    charge.resize(count);
                    double* z = charge.data();
                    move_charge(z,count,owner,rank,rank,comm);
                }
                if (ptr)
                {
                    double* shared_z = ptr + starts[iat];
                    const double* private_z = charge.data();
                    std::copy_n(private_z,count,shared_z);
                    if (rank != owner) RealArray().swap(charge);
                }
                if (rank != owner) continue;
                double* z = charge.data();
                for (int peer = 0; peer < peers; ++peer)
                {
                    const int writer = local % width[peer];
                    if (peer == rank || slot[peer] != writer) continue;
                    move_charge(z,count,rank,peer,rank,comm);
                }
            }
        }
    };

    /// On a single node each owner publishes its disjoint fit directly.
    /// Each receiving node stages the fit in private memory before publication.
    void publish(const std::vector<RealArray>& scales, int rank, int ranks, MPI_Comm comm)
    {
        std::vector<size_t> begin{0};
        for (size_t iat = 0; iat < z.size(); ++iat)
        {
            const size_t next = begin.back()+scales[iat].size()*offsets[iat].size();
            begin.push_back(next);
        }
        const Parallel_Common::SharedMemoryContext context(comm);
        const ShareCharges share_z{z,begin,owners,rank,ranks,comm};
        const size_t entries = begin.back();
        const size_t nat = z.size();
        shared = context.build_parallel(entries,nat,share_z);
        for (size_t iat = 0; iat < z.size(); ++iat)
        {
            const int n = dimension(scales[iat].size());
            const RealArray transform = equivalent.projection(offsets[iat]);
            const double* solution = shared ? shared->data()+begin[iat] : z[iat].data();
            green.load(iat,n,solution,offsets[iat],transform,equivalent.nodes);
        }
    }
};
}
}
#endif
