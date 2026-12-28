#ifndef ABACUS_RIRS_GAMMA_EXCHANGE_H
#define ABACUS_RIRS_GAMMA_EXCHANGE_H
#include "fine.h"
#include "direct_grid.h"
#include "fit.h"
#include "source_lcao/module_ri/exx_lri.h"
#include <RI/global/Tensor.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include "source_base/tool_quit.h"
#include <utility>
#include "coulomb_projection.h"
#include "linalg.h"
#include "config.h"
#include "local_fit.h"
#include "sampling.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_lcao/module_ri/conv_coulomb_pot_k.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_device.h"
#include <functional>
#include <memory>
#ifdef __CUSOLVERMP
#include "source_hsolver/kernels/cusolvermp_context.h"
#endif

class UnitCell;

namespace rirs
{
inline void release_ks_solver(bool release)
{
#ifdef __CUSOLVERMP
    if (release)
        hsolver::release_cusolvermp_contexts();
#endif
}

struct BlochExchange;
struct Kernel
{
    using Basis = std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>;
    Basis extended;
    double tail_width=0.;

    /// The finite LRI potential is inconsistent with the full reciprocal metric.
    const Basis& screened() const
    {
        if (extended.empty()) throw std::logic_error("RI-RS requires an extended screened potential");
        return extended;
    }
    // Own the extended tables for both integration passes and the ionic
    // adjoint. The LRI metric, image bounds and global input stay unchanged.
    void extend(const Basis& bare, const CoulombParam& settings, double omega, double lengths)
    {
        if (!(omega > 0.) || !(lengths > taper_length))
            throw std::invalid_argument("RI-RS requires nonzero screening and a matched Coulomb tail");
        tail_width = config.grid.smooth_aux ? 0. : taper_length / omega;
        extended.resize(bare.size());
        for (size_t t=0;t<bare.size();++t)
        {
            extended[t].resize(bare[t].size());
            for (size_t l=0;l<bare[t].size();++l)
                for (const Numerical_Orbital_Lm& f:bare[t][l])
                {
                    const double ratio=screened_mesh_ratio(f.getNr(),f.get_rab().back(),omega,lengths);
                    extended[t][l].push_back(Conv_Coulomb_Pot_K::cal_orbs_ccp(f,settings,ratio));
                }
        }
        for (ModuleBase::Sph_Bessel_Recursive::D2& table:ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
            table.release_workspace();
    }

    ReferenceGrid reference;
    RadialTable radial;
    PotentialData field;
    std::shared_ptr<BlochExchange> bloch;
    std::shared_ptr<linear::LinearState> linear;
    // Recreate the same immutable distribution after releasing GPU workspaces.
    distributed::ProcessGrid grid() const
    {
        const int n=dimension(points.size());
        return distributed::fit_layout(rank,ranks,n,metric_width);
    }
    std::vector<int> rows;
    const RirsConfig config;
    Kernel(bool strain_in, const UnitCell& lattice, const RirsConfig& options)
        : reference(options.atomic_grid), config(options), strain(strain_in), cell(&lattice) {}

    const bool strain;
    bool keep_density = true;
    std::function<void(const Row&,Row&,bool,Row*)> integrate;
    const UnitCell* cell=nullptr;
    Row x;
    Row kernel;
    Points points;
    std::vector<Row> densities;
    std::vector<int> ao;
    MPI_Comm comm;
    bool differentiated=false;
    int rank=0;
    int ranks=1;
    int metric_width=0;
};

inline void require_atoms(int nat)
{
    if (nat<=0) throw std::invalid_argument("RI-RS requires at least one atom");
}

template<class CV, class Cell, class Orbitals>
void prepare(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
             MPI_Comm comm, Kernel& k)
{
    const Parallel::ParaWorld world=Parallel::ParaWorld::make_mpi("rirs",comm);
    const int rank=world.rank();
    const int size=world.size();
    const int nat=cell.nat;
    require_atoms(nat);
    const int alpha = k.config.alpha;
    const Orbitals& auxiliary=k.screened();
    const Geometry g(cell,cv,basis,auxiliary,k.tail_width);
    const int m=g.ao.back();
    const int n=dimension(size_t(alpha)*m);
    const int p=g.aux.back();
    const distributed::ProcessGrid shape=distributed::fit_layout(rank,size,n,p);
    if (k.config.linear.enabled)
        k.points = k.reference.sample_linear(g, basis, alpha, lp, cutoff, rank, size, comm);
    else
        k.points=k.reference.sample(g,basis,alpha,lp,cutoff,rank,size,comm);
    k.radial.sphere.reference=k.reference.lattice;
    k.radial.sphere.radius=reciprocal_cutoff(cv.raw_basis(false),k.radial.split.omega,k.config.g_tol);
    k.comm=comm;
    k.rank=rank;
    k.ranks=size;
    k.ao=g.ao;
    k.metric_width=p;
    const LinearConfig& lin_cfg = k.config.linear;
    if (lin_cfg.enabled)
    {
        k.linear = std::make_shared<linear::LinearState>(lin_cfg, k.config.grid);
        k.linear->initialize(cv, cell, basis, k.points, alpha, cutoff,
                             k.radial.split.omega, k.tail_width, auxiliary, k.radial.sphere.radius, rank, size);
        return;
    }
    k.rows=shape.sampling_rows(n);
    {
        const int local=k.rows.size();
        k.x.resize(size_t(local)*m);
        #pragma omp parallel for schedule(dynamic)
        for (size_t start=0; start<size_t(local); start+=shape.sample_block)
        {
            const int width=std::min<size_t>(shape.sample_block,local-start);
            const int offset=k.rows[start];
            const Points batch(k.points.begin()+offset,k.points.begin()+offset+width);
            const Row values=g.samples(batch,cutoff,basis);
            for (int j=0;j<m;++j)
                std::copy_n(values.data()+size_t(j)*width,width,k.x.data()+size_t(j)*local+start);
        }
        distributed::Grid grid(shape);
        Row v=distributed_fourier(cv,cell,shape,nullptr,false,k.radial);
        distributed::Matrix metric(grid,k.metric_width,k.metric_width);
        metric.load(v);
        Row().swap(v);
        distributed::whiten(metric,k.kernel);
    }
    std::vector<Row> points(nat);
    if (k.radial.split.gamma)
    {
        Points centers(nat);
        for (int a=0;a<nat;++a) centers[a]=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        const Point gamma;
        const Orbitals& bare=cv.raw_basis(false);
        build_potential(k.field,k.radial.split,g,gamma,false,k.reference.lattice,centers,bare,k.radial.radial,k.strain);
    }
    k.integrate=[&auxiliary,&basis,&k,g,rank,size,points,n,m,p,nat,shape](const Row& a,Row& b,bool back,Row* forces) mutable {
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("RI-RS sampling memory");
        const size_t capacity = sample_row_capacity(m,p,available);
        const int width = std::min<size_t>(n,capacity);
        const bool ionic = forces != nullptr;
        const DirectGrid grid(shape,k.comm,n,m,p,width,back,ionic);
        DirectCenter center;
        BlasHandle work;
        grid.integrate(nat,a,b,[&](int atom,int rows,const Row& input,Row& output) {
            if (center.atom != atom)
            {
                center.samples.blocks.clear();
                center.samples.cached = 0;
                center.atom = atom;
                center.tile = 0;
            }
            fine_rhs<false>(work.handle, basis, auxiliary, g, input, rows, rank, size, output, &points,
                            back, forces, nullptr, k.field, k.config, &center);
        });
    };
}

// Return F=tr(Z^T G Z V^-1) and half its derivative before spin and sign.
struct IonicBars
{
    Row x;
    Row xd;
    Buffer metric;
};
inline double fit_gamma(Kernel& k, GPU& gpu, const Row& d, Row* gradient, IonicBars* bars)
{
    const int local = k.rows.size();
    const int m = k.ao.back();
    const int n = k.points.size();
    const int p = k.metric_width;
    Row xd = gpu.multiply(local, m, m, k.x, d);
    gpu.clear();
    Row y(size_t(local) * p);
    k.integrate(xd, y, false, nullptr);
    Row u;
    double energy;
    {
        const distributed::ProcessGrid shape = k.grid();
        distributed::Grid grid(shape);
        Row* output = gradient || bars ? &u : nullptr;
        Buffer* dv = bars ? &bars->metric : nullptr;
        energy = distributed::fit(grid, n, m, p, k.kernel, k.x, xd, y, output, dv);
    }
    if (!gradient && !bars) return energy;
    Row back(k.x.size());
    k.integrate(xd, back, true, nullptr);
    if (bars)
    {
        Row copy;
        if (gradient) copy = u;
        Row& dx = gradient ? copy : u;
        for (size_t i = 0; i < dx.size(); ++i) dx[i] = 4 * (dx[i] + back[i]);
        if (!gradient) Row().swap(back);
        bars->x = gpu.multiply(local, m, m, dx, d);
        bars->xd = std::move(xd);
    }
    if (gradient)
    {
        for (size_t i = 0; i < u.size(); ++i) u[i] += 2 * back[i];
        *gradient = gpu.multiply(m, m, local, k.x, u, false, true);
        sum_matrix(gradient->data(), gradient->size(), k.comm);
    }
    return energy;
}

/// Assemble Gamma exchange on the same distributed atom pairs as the density.
template<class D>
void update_gamma(Kernel& k, const D& ds, Exx_LRI<double>& ex, bool separate_loop)
{
    if (ds.size()!=1 && ds.size()!=2)
        throw std::invalid_argument("RI-RS requires one or two spin densities");
    release_ks_solver(k.config.ks_release);
    const int m=k.ao.back();
    GPU gpu;
    ex.Hexxs.clear();
    ex.Hexxs.resize(ds.size());
    ex.Eexx=0;
    k.densities.clear();
    k.differentiated=false;
    if (k.linear)
    {
        const size_t spins = ds.size();
        k.linear->begin_exchange(spins);
        std::unique_ptr<linear::OperatorSlice> op;
        if (k.config.linear.mix_operator) op.reset(new linear::OperatorSlice(k.ao, k.rank, k.ranks));
        const double weight = ds.size() == 1 ? 2. : 1.;
        try
        {
            for (size_t s = 0; s < ds.size(); ++s)
            {
                const double value = k.linear->exchange_spin(s, k.points, ds[s], ex.Hexxs[s], k.keep_density,
                                                             k.comm, op.get());
                if (!std::isfinite(value)) throw std::runtime_error("nonfinite RI-RS exchange energy");
                ex.Eexx -= weight * value;
            }
        }
        catch (const linear::NonpositiveCurvature& error)
        {
            const LinearLayout& layout = k.linear->layout;
            const bool complete = std::all_of(layout.q_nbrs.begin(), layout.q_nbrs.end(),
                [&](const std::vector<int>& row) { return row.size() == layout.blocks.size(); });
            if (complete) throw;
            const double tail = linear::omitted_density(layout, ds, k.comm);
            if (!k.rank)
            {
                std::ostringstream message;
                message << error.what() << " at rq=" << k.linear->cfg.rq
                        << " bohr. Long-range D tail ||D_out||/||D||=" << tail
                        << ". Discarding coefficients and retrying the complete local operator.";
                const std::string warning = message.str();
                ModuleBase::WARNING("RI-RS linear", warning);
                std::fprintf(stderr, "WARNING: %s\n", warning.c_str());
            }
            // Rebuild Q, V, density support and all spin histories together. Keep ro and quadrature fixed.
            LinearConfig full = k.linear->cfg;
            full.rq = std::numeric_limits<double>::infinity();
            std::shared_ptr<linear::LinearState> retry = std::make_shared<linear::LinearState>(full, k.config.grid);
            retry->ao_cutoff = k.linear->ao_cutoff;
            retry->ao_basis = k.linear->ao_basis;
            retry->aux_screened = k.linear->aux_screened;
            retry->base_geom = std::move(k.linear->base_geom);
            retry->aux_cells = std::move(k.linear->aux_cells);
            retry->metric = std::move(k.linear->metric);
            k.linear = std::move(retry);
            k.linear->build_operator(k.points, k.config.alpha, k.rank, k.ranks);
            update_gamma(k, ds, ex, separate_loop);
            if (!k.rank)
                std::fprintf(stderr, "RI-RS local PCG converged with the complete operator (tol=%g).\n", full.tol);
            return;
        }
        if (op) k.linear->mixing.update(*op, ex.Hexxs, k.comm);
        return;
    }
    for (size_t s=0;s<ds.size();++s)
    {
        Row d(size_t(m)*m);
        for (const typename D::value_type::value_type& left:ds[s])
            for (const typename D::value_type::mapped_type::value_type& right:left.second)
            {
                const int a=left.first;
                const int b=right.first.first;
                for (int i=0;i<k.ao[a+1]-k.ao[a];++i)
                    for (int j=0;j<k.ao[b+1]-k.ao[b];++j)
                        d[k.ao[a]+i+size_t(m)*(k.ao[b]+j)]+=right.second(i,j);
            }
        sum_matrix(d.data(),d.size(),k.comm);
        if (!separate_loop)
        {
            LocalSolver solver;
            solver.project_density(m, d, gpu);
        }
        Row h;
        const double value = fit_gamma(k, gpu, d, &h, nullptr);
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite RI-RS exchange energy");
        ex.Eexx-=(ds.size()==1?2.:1.)*value;
        for (const typename D::value_type::value_type& left : ds[s])
        {
            const int a = left.first;
            const size_t na = k.ao[a + 1] - k.ao[a];
            for (const typename D::value_type::mapped_type::value_type& right : left.second)
            {
                const int b = right.first.first;
                const size_t nb = k.ao[b + 1] - k.ao[b];
                RI::Tensor<double> block({na, nb});
                for (size_t i = 0; i < na; ++i)
                    for (size_t j = 0; j < nb; ++j)
                    {
                        const double element = -h[k.ao[a] + i + size_t(m) * (k.ao[b] + j)]
                                               - h[k.ao[b] + j + size_t(m) * (k.ao[a] + i)];
                        if (!std::isfinite(element))
                            throw std::runtime_error("nonfinite RI-RS exchange matrix");
                        block(i, j) = element;
                    }
                ex.Hexxs[s][a][{b, {0, 0, 0}}] = std::move(block);
            }
        }
        k.densities.push_back(std::move(d));
    }
}
template<class D>
void update_gamma(Kernel&,const D&,Exx_LRI<std::complex<double>>&,bool)
{
    throw std::logic_error("complex density on the real Gamma path");
}

template<class Samples, class Cell, class Basis>
void sampling_gradient(const Samples& k, const Cell& cell, const Geometry& g, const Basis& basis,
                       double cutoff, Row& bars, Row& forces)
{
    const int local = k.rows.size();
    if (!local) return;
    const int m = g.ao.back();
    const int alpha = k.points.size() / m;
    const int strain = forces.size() > size_t(3) * cell.nat ? 3 * cell.nat : 0;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    Row tables;
    const Basis* aux = nullptr;
    const GridPlan& plan = k.config.grid;
    orbital_tables(basis, aux, g, plan, tables, offsets, counts);
    Row images;
    for (size_t j = 0; j < g.images.size(); ++j)
    {
        const int atom = g.images[j].first;
        const int type = g.type[atom];
        const Point& r = g.centers[j];
        const double lmax = basis[type].size() - 1;
        const double reach = std::min(cutoff, g.ao_radius[type]);
        images.insert(images.end(), {r.x, r.y, r.z, double(offsets[atom]), double(counts[atom]),
                                    lmax, reach, double(atom)});
    }

    const int count = g.images.size();
    const size_t fixed = sampling_sum({tables.size(), images.size(), forces.size()});
    const size_t per_row = size_t(m) + 7;
    const int cap = std::min(local, 2048);
    const int tile = sampling_tile_points(fixed, per_row, cap);
    Buffer radial;
    Buffer centers;
    Buffer points;
    Buffer adjoint;
    Buffer result;
    radial.load(tables);
    centers.load(images);
    adjoint.reserve(size_t(tile) * m);
    Row partial(forces.size());
    result.load(partial);
    Row xyz;
    for (int first = 0; first < local; first += tile)
    {
        const int rows = std::min(tile, local - first);
        xyz.clear();
        for (int i = 0; i < rows; ++i)
        {
            const int id = k.rows[first + i];
            const int column = id / alpha;
            const int a = std::upper_bound(g.ao.begin(), g.ao.end(), column) - g.ao.begin() - 1;
            const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
            const Point& q = k.points[id];
            xyz.insert(xyz.end(), {q.x, q.y, q.z, double(a), center.x, center.y, center.z});
        }
        points.load(xyz);
        const double* start = bars.data() + first;
        const size_t width = size_t(rows) * sizeof(double);
        const size_t pitch = size_t(local) * sizeof(double);
        if (cudaMemcpy2D(adjoint.data, width, start, pitch, width, m, cudaMemcpyHostToDevice) != cudaSuccess)
            throw std::runtime_error("RI-RS point adjoint upload");
        point_response(rows, count, strain, points.data, centers.data, radial.data, adjoint.data, result.data);
    }
    const size_t bytes = partial.size() * sizeof(double);
    if (cudaMemcpy(partial.data(), result.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("RI-RS point gradient");
    for (size_t i = 0; i < forces.size(); ++i) forces[i] += partial[i];
}

template<class CV, class Cell, class Basis, class Ex>
void differentiate(Kernel& k, CV& cv, const Cell& cell, const Basis& basis, double cutoff, Ex& ex)
{
    if (k.differentiated) return;
    release_ks_solver(k.config.ks_release);
    const size_t nf = size_t(3) * cell.nat;
    const size_t spins = k.linear ? k.linear->densities.size() : k.densities.size();
    const double spin_factor = spins == 1 ? -2. : -1.;
    Row sum(nf + (k.strain ? 9 : 0));
    if (k.linear)
    {
        for (size_t s = 0; s < spins; ++s)
        {
            k.linear->differentiate_spin(s, k.points, *k.linear->densities[s],
                                         k.strain, k.comm, spin_factor, sum);
        }
    }
    else
    {
        const Basis& auxiliary = k.screened();
        const Geometry g(cell, cv, basis, auxiliary, k.tail_width);
        GPU gpu;
        for (const Row& d : k.densities)
        {
            IonicBars bars;
            fit_gamma(k,gpu,d,nullptr,&bars);
            gpu.clear();

            Row forces(sum.size());
            Row rhs;
            k.integrate(bars.xd,rhs,true,&forces);
            Row().swap(bars.xd);
            sampling_gradient(k,cell,g,basis,cutoff,bars.x,forces);
            Row().swap(bars.x);
            // Reciprocal derivatives enter with the opposite sign to the real-space forces.
            Row metric(bars.metric.capacity);
            distributed::download(metric.data(),bars.metric.data,metric.size());
            bars.metric.clear();
            const distributed::ProcessGrid shape=k.grid();
            const Row dv=distributed_fourier(cv,cell,shape,&metric,k.strain,k.radial);
            for (size_t i = 0; i < sum.size(); ++i)
                sum[i] += spin_factor * (forces[i] - dv[i]);
        }
    }
    sum_matrix(sum.data(),sum.size(),k.comm);
    ex.force_exx.create(cell.nat,3);
    std::copy_n(sum.begin(),nf,ex.force_exx.c);
    if (k.strain)
    {
        double* raw=sum.data()+nf;
        const double scale=1./cell.omega;
        exchange_stress(ex,raw,scale,k.rank);
    }
    k.differentiated = true;
}
} // namespace rirs
#endif
