#ifndef ABACUS_RIRS_STATIC_ADJOINT_H
#define ABACUS_RIRS_STATIC_ADJOINT_H
#include "static_fit.h"

namespace rirs
{
namespace sparse
{
/// Accumulate one term in the total derivative.
inline void accumulate(RealArray& to, const RealArray& from)
{
    for (size_t i = 0; i < to.size(); ++i) to[i] += from[i];
}

/// Component derivatives and the moments used by the polar-frame pullback.
struct ExxDerivs
{
    RealArray interpolation;
    RealArray quadrature;
    RealArray partition;
    RealArray cutoff;
    RealArray green;
    RealArray rotation;
    explicit ExxDerivs(size_t n)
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
inline void fit_adjoint(AtomQuadrature<Device>& atom_quad, const AtomGeometry& geom, const BvkMesh& mesh,
                    const ImageBins& bins, const AoSamples& s, int iat, DmWeights& weights,
                    const RealArray& dharmonics, RealArray& xbar, ExxDerivs& derivs, typename Device::Matrices& matrices)
{
    const int n = s.rows;
    const int k = s.columns.size();
    const int nat = geom.type.size();
    const Vec3d center = geom.centers[geom.origins[iat]];
    const NaoGrid<Device> nao_grid(atom_quad.orbitals,atom_quad.points[iat],geom,mesh,bins,iat);
    const int q = dimension(atom_quad.offsets[iat].size());
    const FitMetric dm_metric = weights.dm_metric(s,nao_grid.columns);
    const RealArray xb = dm_metric.project(s,matrices);
    matrices.clear();
    typename Device::Buffer dw;
    dw.zero(atom_quad.points[iat].size());
    const RealArray bar = nao_grid.project_nao(xb,n,atom_quad.offsets[iat],atom_quad.angles[iat],
                                               &dharmonics,derivs.quadrature,derivs.rotation,dw.ptr,nat);
    const PartitionSites sites(geom,iat,center);
    becke_forces<Device>(sites,atom_quad.points[iat],dw.ptr,derivs.partition,nat);
    const RealArray dxb = dm_metric.adjoint(n, bar, matrices);
    accumulate(xbar, dxb);
    // H=XWX^T, G=H^2+ridge (elementwise). dH = -2 H * sym(dB Z^T).
    const RealArray xw = weights.weighted(s, s.columns, matrices);
    constexpr bool trans_right = true;
    const RealArray h = matrices.multiply(n, n, k, xw, s.phi, trans_right);
    const RealArray gram = matrices.multiply(n, n, q, dharmonics, atom_quad.z[iat], trans_right);
    RealArray dh(h.size());
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            dh[i+n*j] = -h[i+n*j]*(gram[i+n*j]+gram[j+n*i]);
    const RealArray dx = matrices.multiply(n, k, n, dh, xw);
    for (size_t i = 0; i < xbar.size(); ++i) xbar[i] += 2.*dx[i];
}

/// Stream P_AD and its pullbacks one point owner at a time.
template<class Device>
inline void proj_adjoint(const AtomGeometry& geom, const FitDomains& support, AtomQuadrature<Device>& atom_quad,
                               const FitParams& params, FockGrid<Device>& fock_grid, ExxDerivs& derivs,
                               std::vector<RealArray>& xbar, std::vector<RealArray>& zbar)
{
    const int nat = geom.type.size();
    const double radius = params.options.radius;
    const double width = params.options.taper;
    const BvkNeighbors pairs(geom, params.mesh, radius);
    const bool strain = derivs.green.size() > size_t(3*nat);
    atom_quad.green.seed_forces(strain);
    for (int iat = params.rank; iat < nat; iat += params.size)
    {
        const Vec3d center = geom.centers[geom.origins[iat]];
        const std::vector<ImagePair> edges = pairs.near(center, radius);
        const std::vector<PairWindow> windows = pairs.windows(center, edges, radius, width);
        RealArray dot(edges.size());
        std::vector<RealArray> pair_adj(edges.size());
        fock_grid.star_adjoint(iat, xbar[iat], pair_adj, dot);
        RealArray vbar;
        for (size_t j = 0; j < edges.size(); ++j)
        {
            const PairWindow& window = windows[j];
            if (window.weight > 0. && window.weight < 1.)
            {
                const double ds = dot[j]/window.weight;
                window.pullback(nat,iat,edges[j].atom,ds,derivs.cutoff);
            }
            const double scale = window.weight;
            for (double x : pair_adj[j]) vbar.push_back(x*scale);
        }
        support.project(iat, edges, params.mesh, fock_grid, atom_quad, &vbar);
    }
    atom_quad.green.download_forces(derivs.green);
    for (int iat = 0; iat < nat; ++iat)
    {
        const RealArray transform = atom_quad.equivalent.projection(atom_quad.offsets[iat]);
        atom_quad.green.pullback(iat,transform,zbar[iat]);
        if (params.size > 1) sum_matrix(zbar[iat].data(),zbar[iat].size(),params.comm);
        if (iat%params.size != params.rank)
        {
            RealArray().swap(atom_quad.z[iat]);
            RealArray().swap(zbar[iat]);
        }
    }
    atom_quad.green.release();
    atom_quad.shared.reset();
}

/// Rotate the sampling grids and the fixed density metric. The lab-frame
/// density torque cancels against the other LCAO terms in the total stress.
template<class Device>
inline void grid_adjoint(const AtomGeometry& geom, const Vec3List& points, FockGrid<Device>& fock_grid,
                    AtomQuadrature<Device>& atom_quad, const FitParams& params, RealArray& forces)
{
    const BvkMesh& mesh = params.mesh;
    const int alpha = params.alpha;
    const int rank = params.rank;
    const int size = params.size;
    const MPI_Comm comm = params.comm;
    const int nat = geom.type.size();
    const double floor = params.options.floor;
    DmWeights weights(params.shells, params.read_dm, comm, floor);
    const BvkPeriod& bvk = params.shells.period;
    const ImageBins bins(geom.centers, geom.grid_radius);
    const FitDomains& support = params.support;
    const bool strain = forces.size() > size_t(3*nat);
    ExxDerivs derivs(forces.size());
    typename Device::Matrices matrices;
    std::vector<RealArray> xbar(nat);
    std::vector<RealArray> zbar(nat);
    proj_adjoint(geom, support, atom_quad, params, fock_grid, derivs, xbar, zbar);
    for (int iat = rank; iat < nat; iat += size)
    {
        const QuadPoints local = atom_points(geom,points,alpha,iat);
        const NaoGrid<Device> samples(atom_quad.orbitals,local,geom,mesh,bins,iat);
        samples.nao_forces(xbar[iat],derivs.interpolation,derivs.rotation,nat,fixed_grid);
        RealArray().swap(xbar[iat]);
    }
    for (int batch = 0; batch < nat; batch += size)
    {
        const int iat = batch+rank;
        if (iat >= nat)
        {
            weights.idle();
            continue;
        }
        const AoSamples s = support.samples(iat, fock_grid, bvk);
        RealArray bar(s.phi.size());
        const int q = dimension(atom_quad.offsets[iat].size());
        const RealArray dy = gram_adjoint<Device>(atom_quad.factor[iat],std::move(zbar[iat]),support.scales[iat],q);
        support.pullback(iat,atom_quad.z[iat],dy,params.options.ridge,derivs.partition);
        fit_adjoint(atom_quad,geom,mesh,bins,s,iat,weights,dy,bar,derivs,matrices);
        RealArray().swap(atom_quad.z[iat]);
        matrices.clear();
        support.scatter_dphi(iat,fock_grid,bvk,s,bar,xbar);
    }
    for (int iat = 0; iat < nat; ++iat)
    {
        if (xbar[iat].empty()) continue;
        const QuadPoints local = atom_points(geom,points,alpha,iat);
        const NaoGrid<Device> samples(atom_quad.orbitals,local,geom,mesh,bins,iat);
        samples.nao_forces(xbar[iat],derivs.interpolation,derivs.rotation,nat,rotating_grid);
    }
    RealArray* terms[] = {&derivs.interpolation,&derivs.quadrature,&derivs.partition,&derivs.cutoff,&derivs.green};
    for (RealArray* term : terms) accumulate(forces,*term);
    sum_matrix(forces.data(),forces.size(),comm);
    if (strain)
    {
        // Green, partition and support terms depend only on relative vectors
        // and shell offsets. Their offset torque cancels the centre torque.
        for (int k = 0; k < 9; ++k)
            derivs.rotation[k] -= derivs.green[3*nat+k]+derivs.partition[3*nat+k];
        sum_matrix(derivs.rotation.data(),9,comm);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const int k = 3*nat+3*i+j;
                forces[k] += rot_deriv(derivs.rotation,i,j);
            }
    }
}
}
}
#endif
