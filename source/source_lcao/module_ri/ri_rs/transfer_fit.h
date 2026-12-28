#ifndef ABACUS_RIRS_TRANSFER_FIT_H
#define ABACUS_RIRS_TRANSFER_FIT_H

#include "fine.h"
#include "bloch.h"
#include "bloch_samples.h"
#include "coulomb_projection.h"
#include "transfer.h"
#include "fit.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_comm.h"
#include "source_cell/unitcell.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace rirs
{
// Sample one primitive cell. Only images in the same BvK class *and*
// carrying the same twist can share a real orbital column in fine_batch.
struct ImageGrid
{
    Geometry orbitals;
    std::vector<CellIndex> shifts;
    Matrix twist;
    std::vector<Row> points;
    Samples samples;
    Points centers;
    int components;

    const RirsConfig& config;
    ImageGrid(const Geometry& g,const Mesh& mesh,bool real_density,const RirsConfig& options)
        : orbitals(g), config(options)
    {
        components=mesh.components(real_density);
        const int nat=g.type.size();
        points.resize(nat);
        shifts.push_back({0,0,0});
        twist.push_back(1.);
        centers.resize(nat);
        for (size_t j=0; j<g.images.size(); ++j)
            if (g.images[j].second==shifts.front()) centers[g.images[j].first]=g.centers[j];
        orbitals.images.clear();
        orbitals.centers.clear();
        for (size_t j=0; j<g.images.size(); ++j)
        {
            double distance=std::numeric_limits<double>::max();
            for (const Point& center:centers)
            {
                const double d=(center-g.centers[j]).norm();
                distance=std::min(distance,d);
            }
            const CellIndex& t=g.images[j].second;
            const int type=g.type[g.images[j].first];
            const double reach=g.grid_radius+g.aux_radius[type];
            if (distance>=g.partition_radius && distance>=reach) continue;
            const Complex phase=Mesh::phase(mesh.origin,t);
            size_t block=0;
            while (block<shifts.size() && (mesh.index(t)!=mesh.index(shifts[block])
                   || std::abs(phase-twist[block])>1.e-10)) ++block;
            if (block==shifts.size())
            {
                shifts.push_back(t);
                twist.push_back(phase);
                for (int a=0; a<nat; ++a)
                {
                    orbitals.type.push_back(g.type[a]);
                    const int end=dimension(size_t(orbitals.ao.back())+g.width(a));
                    const int aux_end=dimension(size_t(orbitals.aux.back())+g.naux(a));
                    orbitals.ao.push_back(end);
                    orbitals.aux.push_back(aux_end);
                }
            }
            const int atom=dimension(block*nat+g.images[j].first);
            orbitals.images.push_back({atom,t});
            orbitals.centers.push_back(g.centers[j]);
        }
    }

    // The columns of the auxiliary projection carry q, while only the
    // orbital samples carry the origin of a shifted Monkhorst-Pack grid.
    Row translation_table(const Mesh& mesh, int q) const
    {
        Row table;
        for (size_t j=0; j<shifts.size(); ++j)
        {
            const Complex phase=mesh.phases[size_t(q)*mesh.count+mesh.index(shifts[j])];
            table.insert(table.end(),{phase.real(),phase.imag(),twist[j].real(),twist[j].imag()});
            for (const CellIndex& l:mesh.cells)
            {
                const int r=mesh.difference(shifts[j],l);
                table.push_back(r);
            }
        }
        for (int l=0; l<mesh.count; ++l)
        {
            const Complex phase=mesh.phases[size_t(q)*mesh.count+l];
            table.insert(table.end(),{phase.real(),phase.imag()});
        }
        return table;
    }

    static void unpack(const Row& values, Row& out) { out=values; }
    static void unpack(const Row& values, Matrix& out)
    {
        const size_t count=out.size();
        for (size_t i=0; i<count; ++i) out[i]=Complex(values[i],values[i+count]);
    }
    static void pack(const Row& input, Row& values) { values=input; }
    static void pack(const Matrix& input, Row& values)
    {
        const size_t count=input.size();
        for (size_t i=0; i<count; ++i)
        {
            values[i]=input[i].real();
            values[i+count]=input[i].imag();
        }
    }

    template<class Basis>
    void integrate(const Basis& basis, const Basis& aux, const BlochSamples& data,
                   std::vector<TransferPanel>& panels, int n, const Buffer& density, Buffer* back, Row* forces)
    {
        if (!n) return;
        const Mesh& mesh = data.mesh;
        const Geometry& g = data.g;
        const bool reverse=back!=nullptr;
        const int p=g.aux.back();
        const int m=g.ao.back();
        const int images=dimension(shifts.size());
        const int nat=g.type.size();
        const size_t image_dofs=3*orbitals.type.size();
        const size_t strain=forces ? forces->size()-size_t(3)*nat : 0;
        Row response(image_dofs+strain);
        Row* gradient=forces ? &response : nullptr;
        TransferTile tile(panels);
        double* adjoint=back ? back->data : nullptr;
        std::vector<Buffer> phases(panels.size());
        std::vector<Buffer> projection(panels.size());
        for (size_t k=0;k<panels.size();++k)
        {
            TransferPanel& panel=panels[k];
            const Row table=translation_table(mesh,panel.q);
            phases[k].load(table);
            if (!reverse) panel.integral.resize(size_t(n)*p*panel.parts);
            projection[k].load(panel.integral);
            const double factor=reverse && !forces ? 2.*panel.weight : panel.weight;
            tile.transfers.push_back({mesh.count,images,m,p,components,panel.parts,factor,phases[k].data,
                                      density.data,projection[k].data,adjoint,nullptr});
        }
        constexpr int max_phase_points = 4096;
        const size_t columns = size_t(images) * (size_t(m) + p);
        const bool ionic = forces != nullptr;
        if (panels.size() > 1 && compact_transfers(n, p, mesh.count, components)
            && transfer_points(columns) <= max_phase_points)
        {
            tile.panel.prepare(mesh, panels, tile.transfers, reverse, ionic);
        }
        const TransferPanel& first=panels.front();
        const GridPass pass = {samples, tile, mesh, shifts, data.support};
        Row unused;
        fine_rhs<true>(data.library.handle, basis, aux, orbitals, unused, n, 0, 1, unused, &points,
                       reverse, gradient, &pass, first.field, config, nullptr);
        for (size_t k=0;!reverse && k<panels.size();++k)
        {
            Row& values=panels[k].integral;
            const size_t bytes=sizeof(double)*values.size();
            if (cudaMemcpy(values.data(),projection[k].data,bytes,cudaMemcpyDeviceToHost)!=cudaSuccess)
                throw std::runtime_error("Bloch transfer download failed");
        }
        if (forces) fold_image_response(response,image_dofs,nat,*forces);
    }
};

// A TransferFit owns one geometry, communicator and q mesh. Retain only
// the host triangle of L(q)^-H. An empty local triangle is still a hit.
template<class T>
class TransferMetrics
{
    std::map<int, std::vector<T>> factors;
    size_t remaining;

  public:
    explicit TransferMetrics(size_t bytes) : remaining(bytes) {}

    template<class Project>
    const std::vector<T>& whitening(distributed::Grid& grid, int p, int q, std::vector<T>& scratch, Project project)
    {
        const typename std::map<int, std::vector<T>>::const_iterator cached = factors.find(q);
        if (cached != factors.end()) return cached->second;

        std::vector<T> metric;
        project(metric);
        scratch = distributed::transfer_whitening(grid, p, metric);
        // POTRF/TRSM are collective. Even ranks with no local columns
        // must make the same decision about the next solve.
        int keep = scratch.capacity() <= remaining / sizeof(T);
        if (grid.size > 1) Parallel::reduce_min(keep, grid.domain);
        if (!keep) return scratch;
        remaining -= scratch.capacity() * sizeof(T);
        return factors.emplace(q, std::move(scratch)).first->second;
    }
};

/// A transfer is a squared norm. Zero is valid for an empty spin channel.
inline void check_transfer_energy(double norm, double bound, int q)
{
    if (!std::isfinite(norm) || !std::isfinite(bound) || norm < 0. || norm > bound)
        throw std::runtime_error("RI-RS invalid Bloch pair norm at q=" + std::to_string(q)
                                 + " (norm=" + std::to_string(norm) + ", bound=" + std::to_string(bound)
                                 + "). Check the Coulomb tail and integration grid.");
}

// The parent domain assembles spin densities and final observables. Each
// q group owns its own sample slab and uses its communicator for the fit.
struct TransferFit
{
    RadialTable radial;
    int rank;
    int size;
    MPI_Comm comm;
    MPICommGroup group;
    std::vector<int> transfers;
    const std::string group_size;
    const bool reuse;

    TransferFit(MPI_Comm communicator, const std::string& width, bool reuse_samples)
        : comm(communicator), group(communicator), group_size(width), reuse(reuse_samples)
    {
        rank = group.grank;
        size = group.gsize;
    }

    void divide(const Mesh& mesh, const Geometry& g, const ImageGrid& fine, int n, bool ionic)
    {
        int parts = 1;
        for (int q = 0; q < mesh.count; ++q)
        {
            if (mesh.opposite(q) != q)
            {
                parts = 2;
                break;
            }
        }
        const int images = dimension(fine.shifts.size());
        const size_t cache = size_t(1) << 30;
        const TransferMemory budget = {n, g.ao.back(), g.aux.back(), mesh.count, images, fine.components,
                                       parts, ionic, distributed::mp_available, cache};
        const Parallel::ParaWorld parent = Parallel::ParaWorld::make_mpi("rirs", comm);
        double available = available_bytes();
        Parallel::reduce_min(available, parent);
        const int width = budget.width(size, available, group_size);
        const int groups = size / width;
        group.divide_group_comm(groups);
        transfers = group_transfers(mesh, group.my_group, groups);
    }

    distributed::ProcessGrid layout(int n, int p) const
    {
        distributed::ProcessGrid shape = distributed::fit_layout(group.rank_in_group, group.nprocs_in_group, n, p);
        shape.comm = group.group_comm;
        return shape;
    }

    template<class CV, class Basis>
    double solve(CV& cv, const UnitCell& cell, const Basis& basis, const Basis& aux, BlochSamples& samples,
                 ImageGrid& fine, const SpinDensity& density, Row* forces)
    {
        if (transfers.empty()) return 0.;
        const int p = samples.g.aux.back();
        const distributed::ProcessGrid shape = layout(samples.n, p);
        distributed::Grid grid(shape);
        samples.contract_density(density, grid.rank, grid.size, grid.comm);
        BlochSamples::GramSlab cache;
        if (transfers.size() > 1)
        {
            const size_t available = available_bytes();
            samples.cache_overlaps(cache, available);
        }
        const bool ionic = forces != nullptr;
        const size_t limit = batch_size(grid, samples, fine, ionic);
        double energy = 0.;
        for (size_t first = 0; first < transfers.size(); first += limit)
        {
            const size_t remaining = transfers.size() - first;
            const size_t length = std::min(limit, remaining);
            energy += batch(grid, cv, cell, basis, aux, samples, fine, forces, first, length, cache);
        }
        for (int r = 0; cache.stride && r < samples.mesh.count; ++r)
        {
            const double* block = cache.adjoints.data + r * cache.stride;
            samples.back_project(r, block);
        }
        if (!std::isfinite(energy)) throw std::runtime_error("nonfinite Bloch exchange energy");
        return grid.rank ? 0. : energy;
    }

  private:
    static constexpr size_t metric_bytes = size_t(64) << 20;
    TransferMetrics<double> real_metrics{metric_bytes};
    TransferMetrics<Complex> complex_metrics{metric_bytes};
    std::map<int, double> norm_bounds;

    // For each G, completeness bounds the sum of squared plane-wave
    // overlaps per occupied state by one. Use the full AO dimension as
    // a conservative upper bound on the number of states per spin.
    double norm_bound(const BlochSamples& samples, int q, double volume)
    {
        const std::map<int, double>::const_iterator stored = norm_bounds.find(q);
        if (stored != norm_bounds.end()) return stored->second;
        const Point& shift = samples.mesh.transfers[q];
        const GammaWaves waves = radial.sphere.enumerate(samples.g.lattice, shift, false);
        double sum = 0.;
        for (const Point& wave : waves.vectors)
        {
            const double q2 = wave.norm2();
            sum += radial.split.metric(q2).value;
        }
        const double bound = samples.m * sum / volume;
        norm_bounds.emplace(q, bound);
        return bound;
    }

    static size_t available_bytes()
    {
        size_t available = 0;
        size_t total = 0;
        const cudaError_t status = cudaMemGetInfo(&available, &total);
        distributed::check(status, "Bloch memory budget");
        return available;
    }

    int batch_size(const distributed::Grid& grid, const BlochSamples& samples, const ImageGrid& fine, bool ionic) const
    {
        if (!reuse || transfers.size() < 2) return 1;
        const int p = samples.g.aux.back();
        const size_t images = fine.shifts.size();
        const size_t available = available_bytes();
        const int tasks = dimension(transfers.size());
        int count = transfer_batch_size(samples.rows, samples.m, p, images, ionic, available, tasks,
                                        samples.mesh.count, fine.components);
        Parallel::reduce_min(count, grid.domain);
        return count;
    }

    // The pair Gram is already projected onto q. Its diagonal response
    // carries the same time-reversal multiplicity as the metric derivative.
    template<class T, class CV>
    double fit_panel(distributed::Grid& grid, CV& cv, const UnitCell& cell, BlochSamples& samples,
                     TransferPanel& panel, Row* forces, TransferMetrics<T>& metrics, BlochSamples::GramSlab& cache)
    {
        const Mesh& mesh = samples.mesh;
        const int n = samples.n;
        const int p = samples.g.aux.back();
        const int q = panel.q;
        const bool paired = mesh.real_boundary();
        const Point& shift = mesh.transfers[q];
        const bool strain = forces && forces->size() > size_t(3) * cell.nat;
        distributed::TransferRows<T> rows;
        Row scale;
        const size_t elements = size_t(samples.rows) * p;
        rows.rhs.resize(elements);
        ImageGrid::unpack(panel.integral, rows.rhs);
        samples.overlap(q, paired, rows.gram, scale, nullptr, grid.domain, cache);
        std::vector<T> scratch;
        std::vector<T> adjoint;
        const std::vector<T>& packed = metrics.whitening(grid, p, q, scratch, [&](std::vector<T>& metric) {
            const std::vector<T>* empty = nullptr;
            shifted_metric(cv, cell, grid, shift, radial, empty, false, metric);
        });
        std::vector<T>* response = forces ? &adjoint : nullptr;
        const double value = distributed::solve_transfer(grid, n, p, scale, rows, packed, response);
        const double bound = norm_bound(samples, q, cell.omega);
        check_transfer_energy(value, bound, q);
        if (forces)
        {
            const Row grad = shifted_metric(cv, cell, grid, shift, radial, &adjoint, strain, scratch);
            for (size_t i = 0; i < grad.size(); ++i) (*forces)[i] -= panel.weight * grad[i];
            std::vector<T>().swap(adjoint);
        }
        for (double& entry : rows.diagonal) entry *= panel.weight;
        samples.overlap(q, paired, rows.gram, scale, &rows.diagonal, grid.domain, cache);
        ImageGrid::pack(rows.rhs, panel.integral);
        return panel.weight * value;
    }

    template<class CV, class Basis>
    double batch(distributed::Grid& grid, CV& cv, const UnitCell& cell, const Basis& basis, const Basis& aux,
                 BlochSamples& samples, ImageGrid& fine, Row* forces, size_t first, size_t length,
                 BlochSamples::GramSlab& cache)
    {
        const Mesh& mesh = samples.mesh;
        const bool paired = mesh.real_boundary();
        const bool strain = forces && forces->size() > size_t(3) * cell.nat;
        std::vector<TransferPanel> panels(length);
        for (size_t k = 0; k < length; ++k)
        {
            TransferPanel& panel = panels[k];
            const int q = transfers[first + k];
            panel.q = q;
            panel.parts = mesh.opposite(q) == q ? 1 : 2;
            panel.weight = double(mesh.multiplicity(q, paired)) / mesh.count;
            if (radial.split.gamma)
            {
                const Basis& bare = cv.raw_basis(false);
                const bool complex_transfer = panel.parts == 2;
                build_potential(panel.field, radial.split, samples.g, mesh.transfers[q], complex_transfer,
                                radial.sphere.reference, fine.centers, bare, radial.radial, strain);
            }
        }
        fine.integrate(basis, aux, samples, panels, samples.rows, samples.density, nullptr, nullptr);
        double energy = 0.;
        for (TransferPanel& panel : panels)
        {
            if (panel.parts == 1)
            {
                energy += fit_panel(grid, cv, cell, samples, panel, forces, real_metrics, cache);
            }
            else
            {
                energy += fit_panel(grid, cv, cell, samples, panel, forces, complex_metrics, cache);
            }
        }
        fine.integrate(basis, aux, samples, panels, samples.rows, samples.density, &samples.adjoint, forces);
        return energy;
    }
};
} // namespace rirs
#endif
