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

struct BarPacket
{
    RealArray bar_values;
    size_t cursor = 0;
};

#ifdef __MPI
inline void irecv_doubles(double* chunk, int length, int source, int tag, MPI_Comm comm, MPI_Request* request)
{
    MPI_Irecv(chunk,length,MPI_DOUBLE,source,tag,comm,request);
}

inline void wait_requests(int count, MPI_Request* requests)
{
    MPI_Waitall(count,requests,MPI_STATUSES_IGNORE);
}
#endif

/// Post all receives before sending. Only counts beyond MPI's int limit split a peer packet.
inline void exchange_bars(std::vector<BarPacket>& send, std::vector<BarPacket>& receive, MPI_Comm comm)
{
#ifdef __MPI
    constexpr int bar_tag = 347;
    constexpr int components = 1;
    size_t total_requests = 0;
    for (const std::vector<BarPacket>* peer_packets : {&receive,&send})
        for (const BarPacket& packet : *peer_packets)
        {
            const size_t count = packet.bar_values.size();
            matrix_chunks(count,components,[&total_requests](size_t, int) { ++total_requests; });
        }
    const int n = dimension(total_requests);
    std::vector<MPI_Request> requests;
    requests.reserve(total_requests);
    for (std::vector<BarPacket>* peer_packets : {&receive,&send})
    {
        const bool sending = peer_packets == &send;
        const size_t peers = peer_packets->size();
        for (size_t peer = 0; peer < peers; ++peer)
        {
            RealArray& bar_values = (*peer_packets)[peer].bar_values;
            const size_t count = bar_values.size();
            matrix_chunks(count,components,[&bar_values,&requests,peer,sending,&comm](size_t first, int length) {
                double* chunk = bar_values.data()+first;
                requests.emplace_back();
                MPI_Request* request = &requests.back();
                if (sending) Parallel_Common::isend_data(chunk,length,peer,bar_tag,comm,request);
                else irecv_doubles(chunk,length,peer,bar_tag,comm,request);
            });
        }
    }
    MPI_Request* pending = requests.data();
    wait_requests(n,pending);
#endif
}

/// Endpoints traverse (centre, point atom, image) in the same order, with one writer per row.
template<class Device>
std::vector<BarPacket> gather_bars(ShellGreen<Device>& green, const std::vector<FitDomains::Owners>& domain,
                                   const std::vector<int>& owners, int rank, int ranks, MPI_Comm comm)
{
    if (ranks == 1) return {};
    std::vector<BarPacket> send(ranks);
    std::vector<BarPacket> receive(ranks);
    const size_t atom_count = owners.size();
    const int nat = dimension(atom_count);
    for (int iat = 0; iat < nat; ++iat)
    {
        const int owner = owners[iat];
        const size_t cols = green.bar_columns(iat);
        for (const FitDomains::Owners::value_type& entry : domain[iat])
        {
            const int source = owners[entry.first.first];
            if (source == owner) continue;
            const size_t count = entry.second.rows.size()*cols;
            if (source == rank) send[owner].cursor += count;
            if (owner == rank) receive[source].cursor += count;
        }
    }
    for (BarPacket& packet : send) packet.bar_values.reserve(packet.cursor);
    for (int iat = 0; iat < nat; ++iat)
    {
        const int owner = owners[iat];
        if (owner != rank) green.pack_bars(iat,send[owner].bar_values);
    }
    for (BarPacket& packet : receive)
    {
        packet.bar_values.resize(packet.cursor);
        packet.cursor = 0;
    }
    exchange_bars(send,receive,comm);
    return receive;
}

template<class Device>
void unpack_bars(ShellGreen<Device>& green, int iat, const FitDomains::Owners& domain, const std::vector<int>& owners,
                 int rank, std::vector<BarPacket>& receive, RealArray& zbar, RealArray& distant)
{
    const int rows = green.local_bars(iat,zbar,distant);
    for (const FitDomains::Owners::value_type& entry : domain)
    {
        const int source = owners[entry.first.first];
        if (source == rank) continue;
        const Selection& subset = entry.second;
        const size_t count = subset.rows.size();
        BarPacket& packet = receive[source];
        const double* bar = packet.bar_values.data()+packet.cursor;
        const double* far = unpack_rows(bar,subset.begin,count,rows,zbar);
        const double* end = unpack_rows(far,subset.begin,count,rows,distant);
        packet.cursor += end-bar;
        if (packet.cursor == packet.bar_values.size()) RealArray().swap(packet.bar_values);
    }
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
    for (int iat : atom_quad.local_atoms)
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
    atom_quad.shared.reset();
    const std::vector<int>& owners = atom_quad.owners;
    for (int iat = 0; iat < nat; ++iat)
        if (params.rank != owners[iat]) RealArray().swap(atom_quad.z[iat]);
    std::vector<BarPacket> receive = gather_bars(atom_quad.green,support.domain,owners,params.rank,params.size,params.comm);
    for (int iat : atom_quad.local_atoms)
    {
        RealArray distant;
        unpack_bars(atom_quad.green,iat,support.domain[iat],owners,params.rank,receive,zbar[iat],distant);
        const RealArray transform = atom_quad.equivalent.projection(atom_quad.offsets[iat]);
        atom_quad.green.pullback(iat,transform,distant,zbar[iat]);
    }
    atom_quad.green.release();
}

/// Rotate the sampling grids and the fixed density metric. The lab-frame
/// density torque cancels against the other LCAO terms in the total stress.
template<class Device>
inline void grid_adjoint(const AtomGeometry& geom, const Vec3List& points, FockGrid<Device>& fock_grid,
                    AtomQuadrature<Device>& atom_quad, const FitParams& params, RealArray& forces)
{
    const BvkMesh& mesh = params.mesh;
    const int alpha = params.alpha;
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
    for (int iat : atom_quad.local_atoms)
    {
        const QuadPoints local = atom_points(geom,points,alpha,iat);
        const NaoGrid<Device> samples(atom_quad.orbitals,local,geom,mesh,bins,iat);
        samples.nao_forces(xbar[iat],derivs.interpolation,derivs.rotation,nat,fixed_grid);
        RealArray().swap(xbar[iat]);
    }
    for (int iat : atom_quad.local_atoms)
    {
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
    atom_quad.finish_batches(weights,size);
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
