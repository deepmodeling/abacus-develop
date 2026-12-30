#ifndef ABACUS_RIRS_STATIC_ADJOINT_H
#define ABACUS_RIRS_STATIC_ADJOINT_H
#include "static_fit.h"

namespace rirs
{
namespace sparse
{
/// Accumulate one term in the total derivative.
inline void accumulate(Row& to, const Row& from)
{
    for (size_t i = 0; i < to.size(); ++i) to[i] += from[i];
}

/// Component derivatives and the moments used by the polar-frame pullback.
struct Contributions
{
    Row interpolation;
    Row quadrature;
    Row partition;
    Row cutoff;
    Row green;
    Row rotation;
    explicit Contributions(size_t n)
    {
        interpolation.resize(n);
        quadrature.resize(n);
        partition.resize(n);
        cutoff.resize(n);
        green.resize(n);
        rotation.resize(9);
    }
};

/// Differentiate one shared weighted least-squares fit at fixed row identities.
template<class Device>
inline void reverse_domain(AtomicGrid<Device>& u, const Geometry& g, const Mesh& mesh,
                    const ImageCells& bins, const Samples& s, int a, Weights& weights,
                    const Row& dharmonics, Row& xbar, Contributions& f, typename Device::Matrices& matrices)
{
    const int n = s.rows;
    const int k = s.columns.size();
    const int nat = g.type.size();
    const Point center = g.centers[g.origins[a]];
    const OrbitalGrid<Device> y(u.orbitals,u.points[a],g,mesh,bins,a);
    const int q = dimension(u.offsets[a].size());
    const FitMetric metric = weights.metric(s,y.columns);
    const Row xb = metric.project(s,matrices);
    matrices.clear();
    typename Device::Buffer dw;
    dw.zero(u.points[a].size());
    const Row bar = y.project(xb,n,u.offsets[a],u.angles[a],&dharmonics,f.quadrature,f.rotation,dw.data,nat);
    const PartitionSites sites(g,a,center,u.rule);
    partition_forces<Device>(sites,u.points[a],dw.data,f.partition,nat);
    const Row dxb = metric.adjoint(n, bar, matrices);
    accumulate(xbar, dxb);
    // H=XWX^T, G=H^2+ridge (elementwise). dH = -2 H * sym(dB Z^T).
    const Row xw = weights.weighted(s, s.columns, matrices);
    const Row h = matrices.multiply(n, n, k, xw, s.phi, true);
    const Row gram = matrices.multiply(n, n, q, dharmonics, u.z[a], true);
    Row dh(h.size());
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            dh[i+n*j] = -h[i+n*j]*(gram[i+n*j]+gram[j+n*i]);
    const Row dx = matrices.multiply(n, k, n, dh, xw);
    for (size_t i = 0; i < xbar.size(); ++i) xbar[i] += 2.*dx[i];
}

/// Stream P_AD and its pullbacks one point owner at a time.
template<class Device>
inline void reverse_projection(const Geometry& g, const SharedSupport& support, AtomicGrid<Device>& u,
                               const FitParameters& params, SparseGrid<Device>& grid, Contributions& f,
                               std::vector<Row>& xbar, std::vector<Row>& zbar)
{
    const int nat = g.type.size();
    const double radius = params.options.radius;
    const double width = params.options.taper;
    const Neighbors pairs(g, params.mesh, radius);
    const bool strain = f.green.size() > size_t(3*nat);
    u.green.seed_forces(strain);
    for (int a = params.rank; a < nat; a += params.size)
    {
        const Point center = g.centers[g.origins[a]];
        const std::vector<Pair> edges = pairs.near(center, radius);
        const std::vector<Window> windows = pairs.windows(center, edges, radius, width);
        Row dot(edges.size());
        std::vector<Row> blocks(edges.size());
        grid.reverse_star(a, xbar[a], blocks, dot);
        Row vbar;
        for (size_t j = 0; j < edges.size(); ++j)
        {
            const Window& window = windows[j];
            if (window.weight > 0. && window.weight < 1.)
            {
                const double ds = dot[j]/window.weight;
                window.pullback(nat,a,edges[j].atom,ds,f.cutoff);
            }
            const double scale = window.weight;
            for (double x : blocks[j]) vbar.push_back(x*scale);
        }
        support.project(a, edges, params.mesh, grid, u, &vbar);
    }
    u.green.download_forces(f.green);
    for (int a = 0; a < nat; ++a)
    {
        const Row transform = u.equivalent.projection(u.offsets[a]);
        u.green.pullback(a,transform,zbar[a]);
        if (params.size > 1) sum_matrix(zbar[a].data(),zbar[a].size(),params.comm);
        if (a%params.size != params.rank)
        {
            Row().swap(u.z[a]);
            Row().swap(zbar[a]);
        }
    }
    u.green.release();
    u.shared.reset();
}

/// Rotate the sampling grids and the fixed fit metric. The lab-frame
/// density torque cancels against the other LCAO terms in the total stress.
template<class Device>
inline void static_adjoint(const Geometry& g, const Points& points, SparseGrid<Device>& grid,
                    AtomicGrid<Device>& u, const FitParameters& params, Row& forces)
{
    const Mesh& mesh = params.mesh;
    const int alpha = params.alpha;
    const int rank = params.rank;
    const int size = params.size;
    const MPI_Comm comm = params.comm;
    const int nat = g.type.size();
    const double floor = params.options.floor;
    Weights weights(params.shells, params.source, comm, floor);
    const Period& bvk = params.shells.period;
    const ImageCells bins(g.centers, g.grid_radius);
    const SharedSupport& support = params.support;
    const bool strain = forces.size() > size_t(3*nat);
    Contributions f(forces.size());
    typename Device::Matrices matrices;
    std::vector<Row> xbar(nat);
    std::vector<Row> zbar(nat);
    reverse_projection(g, support, u, params, grid, f, xbar, zbar);
    for (int a = rank; a < nat; a += size)
    {
        const FinePoints local = local_points(g,points,alpha,a);
        const OrbitalGrid<Device> samples(u.orbitals,local,g,mesh,bins,a);
        samples.forces(xbar[a],f.interpolation,f.rotation,nat,false);
        Row().swap(xbar[a]);
    }
    for (int batch = 0; batch < nat; batch += size)
    {
        const int a = batch+rank;
        if (a >= nat)
        {
            weights.idle();
            continue;
        }
        const Samples s = support.samples(a, grid, bvk);
        Row bar(s.phi.size());
        const int q = dimension(u.offsets[a].size());
        const Row dy = solve_reverse<Device>(u.factor[a],std::move(zbar[a]),support.scales[a],q);
        support.pullback(a,u.z[a],dy,params.options.ridge,f.partition);
        reverse_domain(u,g,mesh,bins,s,a,weights,dy,bar,f,matrices);
        Row().swap(u.z[a]);
        matrices.clear();
        support.unshare(a,grid,bvk,s,bar,xbar);
    }
    for (int a = 0; a < nat; ++a)
    {
        if (xbar[a].empty()) continue;
        const FinePoints local = local_points(g,points,alpha,a);
        const OrbitalGrid<Device> samples(u.orbitals,local,g,mesh,bins,a);
        samples.forces(xbar[a],f.interpolation,f.rotation,nat,true);
    }
    Row* terms[] = {&f.interpolation,&f.quadrature,&f.partition,&f.cutoff,&f.green};
    for (Row* term : terms) accumulate(forces,*term);
    sum_matrix(forces.data(),forces.size(),comm);
    if (strain)
    {
        // Green, partition and support terms depend only on relative vectors
        // and shell offsets. Their offset torque cancels the centre torque.
        for (int k = 0; k < 9; ++k)
            f.rotation[k] -= f.green[3*nat+k]+f.partition[3*nat+k];
        sum_matrix(f.rotation.data(),9,comm);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const int k = 3*nat+3*i+j;
                forces[k] += spin_derivative(f.rotation,i,j);
            }
    }
}
}
}
#endif
