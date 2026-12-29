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
using Packet = std::complex<double>;
using Payload = std::vector<Packet>;
/// Expose the real and imaginary lanes for block packing.
inline double* values(Payload& buffer) { return reinterpret_cast<double*>(buffer.data()); }

/// Packet displacements and counts in communicator order.
struct Peers
{
    std::vector<int> count;
    std::vector<int> offset;
    int total = 0;

    explicit Peers(int ranks) { count.resize(ranks); }

    void finish()
    {
        for (int words : count)
        {
            offset.push_back(total);
            total = dimension(size_t(total) + words);
        }
    }

    size_t bytes(int rank) const { return sizeof(Packet) * (total - count[rank]); }
};

/// Exchange aligned floating-point payloads through the ABACUS wrapper.
inline void exchange_packets(const Peers& from, const Payload& send, const Peers& to, Payload& receive,
                             MPI_Comm comm)
{
    receive.resize(to.total);
    Parallel_Common::alltoallv_data(send.data(), from.count.data(), from.offset.data(),
                                    receive.data(), to.count.data(), to.offset.data(), comm);
}

/// The first exchange sends only requests. Its transpose sends D directly
/// into device upload order. The same offsets return additive K contributions.
struct Route
{
    enum class Order { KohnSham, Adjoint, Columns };
    Peers local;
    Peers remote;
    std::vector<int> position;
    std::vector<int> received;
    std::vector<int> slot;
    MPI_Comm comm;

    Route(const Shells& shells, const std::vector<AOPair>& pairs, Graph& owned, Order order, MPI_Comm world)
        : local(shells.nr*shells.nc), remote(shells.nr*shells.nc), comm(world)
    {
        const int ranks = shells.nr*shells.nc;
        const bool transpose = order == Order::Adjoint;
        const std::array<int,3>& dims = shells.period.shape;
        const size_t ncol = shells.pieces.size()*dims[0]*dims[1]*dims[2];
        const std::function<int(const AOPair&)> destination = [&](const AOPair& p) {
            const size_t col = p.j + shells.pieces.size()*p.cell;
            return order == Order::Columns ? int(col*ranks/ncol) : shells.owner(p);
        };
        Peers one(ranks);
        Peers ask(ranks);
        Peers offer(ranks);
        Payload sizes(ranks);
        Payload incoming;
        std::fill(one.count.begin(),one.count.end(),1);
        one.finish();
        for (const AOPair& p : pairs)
        {
            const AOPair dst = transpose ? shells.opposite(p) : p;
            const int owner = destination(dst);
            ++ask.count[owner];
            local.count[owner] += shells.words(p);
        }
        ask.finish();
        for (int r = 0; r < ranks; ++r)
        {
            local.count[r] = (local.count[r]+1)/2;
            sizes[r] = Packet(ask.count[r],local.count[r]);
        }
        exchange_packets(one,sizes,one,incoming,comm);
        for (int r = 0; r < ranks; ++r)
        {
            offer.count[r] = incoming[r].real();
            remote.count[r] = incoming[r].imag();
        }
        local.finish();
        remote.finish();
        offer.finish();
        Payload outgoing(ask.total);
        std::vector<int> index = ask.offset;
        std::vector<int> word = local.offset;
        for (int& n : word) n *= 2;
        const size_t ns = shells.pieces.size();
        for (const AOPair& p : pairs)
        {
            const AOPair dst = transpose ? shells.opposite(p) : p;
            const int owner = destination(dst);
            outgoing[index[owner]++] = Packet(dst.i,dst.j + ns*dst.cell);
            position.push_back(word[owner]);
            word[owner] += shells.words(p);
        }
        exchange_packets(ask,outgoing,offer,incoming,comm);
        for (int r = 0; r < ranks; ++r)
        {
            int pos = 2*remote.offset[r];
            for (int j = 0; j < offer.count[r]; ++j)
            {
                const Packet& label = incoming[offer.offset[r]+j];
                const size_t code = label.imag();
                const AOPair dst{int(label.real()), int(code%ns), int(code/ns)};
                const int id = owned.insert(dst);
                slot.push_back(id);
                received.push_back(pos);
                pos += shells.words(dst);
            }
        }
    }
};

/// Keep one copy of each requested density block on its KS owner.
struct Requests
{
    Graph owned;
    Route route;
    std::vector<int> start;
    Row density;
    Payload packed;
    Payload transfer;

    Requests(const Graph& graph, MPI_Comm comm)
        : owned(graph.shells), route(graph.shells,graph.pairs,owned,Route::Order::KohnSham,comm)
    {
        size_t words = 0;
        for (const AOPair& p : owned.pairs)
        {
            start.push_back(dimension(words));
            words += owned.shells.words(p);
        }
        density.resize(words);
        transfer.resize(route.remote.total);
    }

    template<class Source>
    void gather(const Source& source)
    {
        source(owned.pairs, start, density);
        double* send = values(transfer);
#pragma omp parallel for schedule(static)
        for (size_t k = 0; k < route.slot.size(); ++k)
        {
            const int id = route.slot[k];
            const int count = owned.shells.words(owned.pairs[id]);
            std::copy_n(density.data()+start[id], count, send+route.received[k]);
        }
        exchange_packets(route.remote,transfer,route.local,packed,route.comm);
    }
};

/// Preserve the original FP64 trace order (R, nu, mu). Each rank gets
/// only products from its contiguous interval of columns. The partial
/// sum crosses each rank boundary once, including empty intervals.
struct OrderedTrace
{
    int rank;
    Graph columns;
    Route route;
    std::vector<int> order;

    OrderedTrace(const Graph& owned, int process, MPI_Comm comm)
        : rank(process), columns(owned.shells),
          route(owned.shells,owned.pairs,columns,Route::Order::Columns,comm)
    {
        columns.seal();
        if (route.slot.size() != columns.pairs.size()) throw std::logic_error("Repeated AO trace block");
        order.resize(columns.pairs.size());
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a, int b) {
            const AOPair& x = columns.pairs[a];
            const AOPair& y = columns.pairs[b];
            return std::tie(x.cell,x.j,x.i) < std::tie(y.cell,y.j,y.i);
        });
    }

    double dot(const Requests& d, const Row& k, Payload& send, Payload& receive)
    {
        const Shells& s = columns.shells;
        send.resize(route.local.total);
        double* products = values(send);
#pragma omp parallel for schedule(static)
        for (size_t id = 0; id < d.owned.pairs.size(); ++id)
        {
            const int n = s.words(d.owned.pairs[id]);
            const int start = d.start[id];
            double* dst = products+route.position[id];
            for (int i = 0; i < n; ++i) dst[i] = d.density[start+i]*k[start+i];
        }
        exchange_packets(route.local,send,route.remote,receive,route.comm);
        const double* terms = values(receive);
        const int last = s.nr*s.nc-1;
        const int tag = 345;
        double energy = 0.;
        if (rank)
        {
            const int previous = rank-1;
            Parallel_Common::recv_data(&energy,1,previous,tag,route.comm,MPI_STATUS_IGNORE);
        }
        for (size_t begin = 0; begin < order.size(); )
        {
            const AOPair& p = columns.pairs[order[begin]];
            size_t end = begin+1;
            while (end < order.size())
            {
                const AOPair& q = columns.pairs[order[end]];
                if (q.cell != p.cell || q.j != p.j) break;
                ++end;
            }
            for (int j = 0; j < s.pieces[p.j].width; ++j)
                for (size_t n = begin; n < end; ++n)
                {
                    const int id = order[n];
                    const int width = s.pieces[columns.pairs[id].i].width;
                    const double* src = terms+route.received[id]+j*width;
                    for (int i = 0; i < width; ++i) energy += src[i];
                }
            begin = end;
        }
        if (rank < last)
        {
            const int next = rank+1;
            Parallel_Common::send_data(&energy,1,next,tag,route.comm);
        }
        Parallel_Common::bcast_data(&energy,1,route.comm,last);
        return energy;
    }
};

/// Persistent bidirectional routes between KS owners and fitting ranks.
class AOExchange
{
    Requests d;
    Graph partners;
    Route reverse;
    OrderedTrace trace;
    std::vector<int> opposite;
    Row k;
    Payload send;
    Payload receive;
  public:
    AOExchange(const Graph& graph, int rank, MPI_Comm comm)
        : d(graph,comm), partners(graph.shells),
          reverse(graph.shells,d.owned.pairs,partners,Route::Order::Adjoint,comm), trace(d.owned,rank,comm)
    {
        // A directed geometric graph is closed under transpose, even when
        // one of the two ranks owns no fitting centers at all.
        for (const AOPair& p : partners.pairs)
        {
            const int id = d.owned.insert(p);
            if (id >= int(d.start.size())) throw std::invalid_argument("Missing reverse AO block");
            opposite.push_back(id);
        }
        partners.seal();
        d.owned.seal();
        k.resize(d.density.size());
    }

    /// The final density is retained only in the local owner distribution.
    const Row& density() const { return d.density; }
    const std::vector<int>& offsets() const { return d.route.position; }
    const std::vector<AOPair>& pairs() const { return d.owned.pairs; }
    const std::vector<int>& start() const { return d.start; }
    size_t count() const { return size_t(2)*d.route.local.total; }
    size_t owned_words() const { return k.size(); }
    double* buffer() { return values(d.packed); }
    std::array<size_t,4> bytes(int rank) const
    {
        return {d.route.remote.bytes(rank), d.route.local.bytes(rank), reverse.local.bytes(rank),
                trace.route.local.bytes(rank)};
    }

    template<class Source>
    void gather(const Source& source) { d.gather(source); }

    /// Sum partial K, contract the ordered trace and send symmetric K to the sink.
    template<class Sink>
    double scatter(const Sink& sink)
    {
        const Route& r = d.route;
        exchange_packets(r.local,d.packed,r.remote,d.transfer,r.comm);
        const double* partial = values(d.transfer);
        std::fill(k.begin(),k.end(),0.);
        const Shells& shells = d.owned.shells;
        for (size_t n = 0; n < r.slot.size(); ++n)
        {
            const int id = r.slot[n];
            const int words = shells.words(d.owned.pairs[id]);
            const double* src = partial + r.received[n];
            double* dst = k.data()+d.start[id];
            for (int i = 0; i < words; ++i) dst[i] += src[i];
        }

        const double energy = trace.dot(d,k,send,receive);
        // Move the transpose after summing all contributors.
        send.resize(reverse.local.total);
        double* transposed = values(send);
#pragma omp parallel for schedule(static)
        for (size_t id = 0; id < pairs().size(); ++id)
        {
            const AOPair& p = pairs()[id];
            const int ni = shells.pieces[p.i].width;
            const int nj = shells.pieces[p.j].width;
            const double* src = k.data()+d.start[id];
            double* dst = transposed+reverse.position[id];
            for (int j = 0; j < nj; ++j)
                for (int i = 0; i < ni; ++i)
                {
                    dst[j+i*nj] = src[i+j*ni];
                }
        }
        exchange_packets(reverse.local,send,reverse.remote,receive,r.comm);
        const double* adjoint = values(receive);
#pragma omp parallel for schedule(static)
        for (size_t n = 0; n < reverse.slot.size(); ++n)
        {
            const int id = opposite[reverse.slot[n]];
            const int words = shells.words(pairs()[id]);
            const double* src = adjoint+reverse.received[n];
            double* dst = k.data()+d.start[id];
            for (int i = 0; i < words; ++i) dst[i] = -(dst[i]+src[i]);
        }
        sink(pairs(),d.start,k);
        return energy;
    }
};

}
}
#endif
