#ifndef ABACUS_RIRS_SPARSE_ROUTE_H
#define ABACUS_RIRS_SPARSE_ROUTE_H

#include "sparse_ao.h"
#include <complex>
#include <cstdio>
#include <functional>
#include <numeric>
#include <tuple>

namespace rirs
{
namespace sparse
{
/// The existing alltoallv wrapper transports pairs of FP64 numbers. Each peer's
/// interval has at most one padding double. No numerical conversion takes place.
using DoublePair = std::complex<double>;
using PackedReals = std::vector<DoublePair>;
/// Expose the real and imaginary lanes for block packing.
inline double* values(PackedReals& dm_k_buf) { return reinterpret_cast<double*>(dm_k_buf.data()); }

/// DoublePair displacements and counts in communicator order.
struct PeerCounts
{
    std::vector<int> count;
    std::vector<int> offset;
    int total = 0;

    explicit PeerCounts(int ranks) { count.resize(ranks); }

    void finish()
    {
        for (int peer_packets : count)
        {
            offset.push_back(total);
            const size_t next_offset = size_t(total) + peer_packets;
            total = dimension(next_offset);
        }
    }

    size_t bytes(int rank) const { return sizeof(DoublePair) * (total - count[rank]); }
};

/// Exchange aligned floating-point payloads through the ABACUS wrapper.
inline void alltoall_ao(const PeerCounts& from, const PackedReals& send, const PeerCounts& to, PackedReals& receive,
                             MPI_Comm comm)
{
    receive.resize(to.total);
    Parallel_Common::alltoallv_data(send.data(), from.count.data(), from.offset.data(),
                                    receive.data(), to.count.data(), to.offset.data(), comm);
}

/// The first exchange sends only requests. Its transpose sends D directly
/// into device upload order. The same offsets return additive K contributions.
struct AoRoute
{
    enum class RouteOrder { KohnSham, Adjoint, Columns };
    PeerCounts local;
    PeerCounts remote;
    std::vector<int> position;
    std::vector<int> received;
    std::vector<int> slot;
    MPI_Comm comm;

    AoRoute(const AoTiling& shells, const std::vector<AOPair>& pairs, AoGraph& owned, RouteOrder order, MPI_Comm world)
        : local(shells.nr*shells.nc), remote(shells.nr*shells.nc), comm(world)
    {
        const int ranks = shells.nr*shells.nc;
        const bool transpose = order == RouteOrder::Adjoint;
        const std::array<int,3>& dims = shells.period.shape;
        const size_t ncol = shells.ao_tiles.size()*dims[0]*dims[1]*dims[2];
        const std::function<int(const AOPair&)> destination = [&](const AOPair& ao_pair) {
            const size_t col = ao_pair.j + shells.ao_tiles.size()*ao_pair.cell;
            return order == RouteOrder::Columns ? int(col*ranks/ncol) : shells.owner(ao_pair);
        };
        PeerCounts one(ranks);
        PeerCounts ask(ranks);
        PeerCounts offer(ranks);
        PackedReals sizes(ranks);
        PackedReals incoming;
        constexpr int count_packet = 1;
        std::fill(one.count.begin(),one.count.end(),count_packet);
        one.finish();
        for (const AOPair& ao_pair : pairs)
        {
            const AOPair dest_pair = transpose ? shells.opposite(ao_pair) : ao_pair;
            const int owner = destination(dest_pair);
            ++ask.count[owner];
            local.count[owner] += shells.tile_elems(ao_pair);
        }
        ask.finish();
        for (int r = 0; r < ranks; ++r)
        {
            local.count[r] = (local.count[r]+1)/2;
            sizes[r] = DoublePair(ask.count[r],local.count[r]);
        }
        alltoall_ao(one,sizes,one,incoming,comm);
        for (int r = 0; r < ranks; ++r)
        {
            offer.count[r] = incoming[r].real();
            remote.count[r] = incoming[r].imag();
        }
        local.finish();
        remote.finish();
        offer.finish();
        PackedReals outgoing(ask.total);
        std::vector<int> index = ask.offset;
        std::vector<int> real_offset = local.offset;
        for (int& n : real_offset) n *= 2;
        const size_t ns = shells.ao_tiles.size();
        for (const AOPair& ao_pair : pairs)
        {
            const AOPair dest_pair = transpose ? shells.opposite(ao_pair) : ao_pair;
            const int owner = destination(dest_pair);
            const size_t ao_column = dest_pair.j + ns*dest_pair.cell;
            outgoing[index[owner]++] = DoublePair(dest_pair.i,ao_column);
            position.push_back(real_offset[owner]);
            real_offset[owner] += shells.tile_elems(ao_pair);
        }
        alltoall_ao(ask,outgoing,offer,incoming,comm);
        for (int r = 0; r < ranks; ++r)
        {
            int pos = 2*remote.offset[r];
            for (int j = 0; j < offer.count[r]; ++j)
            {
                const DoublePair& label = incoming[offer.offset[r]+j];
                const size_t code = label.imag();
                const AOPair dest_pair{int(label.real()), int(code%ns), int(code/ns)};
                const int id = owned.insert(dest_pair);
                slot.push_back(id);
                received.push_back(pos);
                pos += shells.tile_elems(dest_pair);
            }
        }
    }
};

/// Keep one copy of each requested density block on its KS owner.
struct DmRequests
{
    AoGraph owned;
    AoRoute route;
    std::vector<int> dm_offsets;
    RealArray density;
    PackedReals packed;
    PackedReals transfer;

    DmRequests(const AoGraph& ao_graph, MPI_Comm comm)
        : owned(ao_graph.shells), route(ao_graph.shells,ao_graph.pairs,owned,AoRoute::RouteOrder::KohnSham,comm)
    {
        size_t dm_elems = 0;
        for (const AOPair& ao_pair : owned.pairs)
        {
            const int dm_offset = dimension(dm_elems);
            dm_offsets.push_back(dm_offset);
            dm_elems += owned.shells.tile_elems(ao_pair);
        }
        density.resize(dm_elems);
        transfer.resize(route.remote.total);
    }

    template<class DmReader>
    void gather(const DmReader& read_dm)
    {
        read_dm(owned.pairs, dm_offsets, density);
        double* send = values(transfer);
#pragma omp parallel for schedule(static)
        for (size_t k = 0; k < route.slot.size(); ++k)
        {
            const int id = route.slot[k];
            const int count = owned.shells.tile_elems(owned.pairs[id]);
            const double* dm_src = density.data()+dm_offsets[id];
            double* dm_dst = send+route.received[k];
            std::copy_n(dm_src, count, dm_dst);
        }
        alltoall_ao(route.remote,transfer,route.local,packed,route.comm);
    }
};

/// Preserve the original FP64 trace order (R, nu, mu). Each rank gets
/// only products from its contiguous interval of columns. The partial
/// sum crosses each rank boundary once, including empty intervals.
struct OrderedTrace
{
    int rank;
    AoGraph columns;
    AoRoute route;
    std::vector<int> order;

    OrderedTrace(const AoGraph& owned, int process, MPI_Comm comm)
        : rank(process), columns(owned.shells),
          route(owned.shells,owned.pairs,columns,AoRoute::RouteOrder::Columns,comm)
    {
        columns.seal();
        if (route.slot.size() != columns.pairs.size()) throw std::logic_error("Repeated AO trace block");
        order.resize(columns.pairs.size());
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[this](int lhs, int rhs) {
            const AOPair& x = columns.pairs[lhs];
            const AOPair& y = columns.pairs[rhs];
            return std::tie(x.cell,x.j,x.i) < std::tie(y.cell,y.j,y.i);
        });
    }

    double dot(const DmRequests& dm_req, const RealArray& k, PackedReals& send, PackedReals& receive)
    {
        const AoTiling& s = columns.shells;
        send.resize(route.local.total);
        double* products = values(send);
#pragma omp parallel for schedule(static)
        for (size_t id = 0; id < dm_req.owned.pairs.size(); ++id)
        {
            const int n = s.tile_elems(dm_req.owned.pairs[id]);
            const int dm_offsets = dm_req.dm_offsets[id];
            double* trace_col = products+route.position[id];
            for (int i = 0; i < n; ++i) trace_col[i] = dm_req.density[dm_offsets+i]*k[dm_offsets+i];
        }
        alltoall_ao(route.local,send,route.remote,receive,route.comm);
        const double* terms = values(receive);
        const int last = s.nr*s.nc-1;
        constexpr int trace_tag = 345;
        constexpr int one_trace = 1;
        double energy = 0.;
        if (rank)
        {
            const int previous = rank-1;
            Parallel_Common::recv_data(&energy,one_trace,previous,trace_tag,route.comm,MPI_STATUS_IGNORE);
        }
        for (size_t begin = 0; begin < order.size(); )
        {
            const AOPair& ao_pair = columns.pairs[order[begin]];
            size_t end = begin+1;
            while (end < order.size())
            {
                const AOPair& q = columns.pairs[order[end]];
                if (q.cell != ao_pair.cell || q.j != ao_pair.j) break;
                ++end;
            }
            for (int j = 0; j < s.ao_tiles[ao_pair.j].width; ++j)
                for (size_t n = begin; n < end; ++n)
                {
                    const int id = order[n];
                    const int width = s.ao_tiles[columns.pairs[id].i].width;
                    const double* term_col = terms+route.received[id]+j*width;
                    for (int i = 0; i < width; ++i) energy += term_col[i];
                }
            begin = end;
        }
        if (rank < last)
        {
            const int next = rank+1;
            Parallel_Common::send_data(&energy,one_trace,next,trace_tag,route.comm);
        }
        Parallel_Common::bcast_data(&energy,one_trace,route.comm,last);
        return energy;
    }
};

/// Persistent bidirectional routes between KS owners and fitting ranks.
class AoFockRoute
{
    DmRequests dm_req;
    AoGraph partners;
    AoRoute reverse;
    OrderedTrace trace;
    std::vector<int> opposite;
    RealArray k;
    PackedReals send;
    PackedReals receive;
  public:
    AoFockRoute(const AoGraph& ao_graph, int rank, MPI_Comm comm)
        : dm_req(ao_graph,comm), partners(ao_graph.shells),
          reverse(ao_graph.shells,dm_req.owned.pairs,partners,AoRoute::RouteOrder::Adjoint,comm), trace(dm_req.owned,rank,comm)
    {
        // A directed AO graph is closed under transpose, even when
        // one of the two ranks owns no fitting centers at all.
        for (const AOPair& ao_pair : partners.pairs)
        {
            const int id = dm_req.owned.insert(ao_pair);
            if (id >= int(dm_req.dm_offsets.size())) throw std::invalid_argument("Missing reverse AO block");
            opposite.push_back(id);
        }
        partners.seal();
        dm_req.owned.seal();
        k.resize(dm_req.density.size());
    }

    /// The final density is retained only in the local owner distribution.
    const RealArray& density() const { return dm_req.density; }
    const std::vector<int>& offsets() const { return dm_req.route.position; }
    const std::vector<AOPair>& pairs() const { return dm_req.owned.pairs; }
    const std::vector<int>& dm_offsets() const { return dm_req.dm_offsets; }
    size_t count() const { return size_t(2)*dm_req.route.local.total; }
    size_t owned_elems() const { return k.size(); }
    double* dm_k_buf() { return values(dm_req.packed); }
    std::array<size_t,4> bytes(int rank) const
    {
        return {dm_req.route.remote.bytes(rank), dm_req.route.local.bytes(rank), reverse.local.bytes(rank),
                trace.route.local.bytes(rank)};
    }

    template<class DmReader>
    void gather(const DmReader& source) { dm_req.gather(source); }

    /// Sum partial K, contract the ordered trace and send symmetric K to the sink.
    template<class Sink>
    double scatter(const Sink& sink)
    {
        const AoRoute& r = dm_req.route;
        alltoall_ao(r.local,dm_req.packed,r.remote,dm_req.transfer,r.comm);
        const double* partial = values(dm_req.transfer);
        std::fill(k.begin(),k.end(),0.);
        const AoTiling& shells = dm_req.owned.shells;
        for (size_t n = 0; n < r.slot.size(); ++n)
        {
            const int id = r.slot[n];
            const int tile_size = shells.tile_elems(dm_req.owned.pairs[id]);
            const double* k_part = partial + r.received[n];
            double* k_owned = k.data()+dm_req.dm_offsets[id];
            for (int i = 0; i < tile_size; ++i) k_owned[i] += k_part[i];
        }

        const double energy = trace.dot(dm_req,k,send,receive);
        // Move the transpose after summing all contributors.
        send.resize(reverse.local.total);
        double* transposed = values(send);
#pragma omp parallel for schedule(static)
        for (size_t id = 0; id < pairs().size(); ++id)
        {
            const AOPair& ao_pair = pairs()[id];
            const int ni = shells.ao_tiles[ao_pair.i].width;
            const int nj = shells.ao_tiles[ao_pair.j].width;
            const double* k_part = k.data()+dm_req.dm_offsets[id];
            double* k_transpose = transposed+reverse.position[id];
            for (int j = 0; j < nj; ++j)
                for (int i = 0; i < ni; ++i)
                {
                    k_transpose[j+i*nj] = k_part[i+j*ni];
                }
        }
        alltoall_ao(reverse.local,send,reverse.remote,receive,r.comm);
        const double* adjoint = values(receive);
#pragma omp parallel for schedule(static)
        for (size_t n = 0; n < reverse.slot.size(); ++n)
        {
            const int id = opposite[reverse.slot[n]];
            const int tile_size = shells.tile_elems(pairs()[id]);
            const double* k_transpose = adjoint+reverse.received[n];
            double* k_owned = k.data()+dm_req.dm_offsets[id];
            for (int i = 0; i < tile_size; ++i) k_owned[i] = -(k_owned[i]+k_transpose[i]);
        }
        sink(pairs(),dm_req.dm_offsets,k);
        return energy;
    }
};

}
}
#endif
