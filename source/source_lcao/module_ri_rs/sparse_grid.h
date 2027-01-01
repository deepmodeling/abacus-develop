#ifndef ABACUS_RIRS_SPARSE_GRID_H
#define ABACUS_RIRS_SPARSE_GRID_H

#include "local_exx_solver.h"
#include "sparse_ao.h"
#include <deque>
#include <map>
#include <unordered_map>
#include <memory>

namespace rirs
{
namespace sparse
{
/// Column labels are orbital + orbitals_per_cell * cyclic_cell.
struct Samples
{
    int rows = 0;
    std::vector<int> columns;
    Row phi;
};

/// Unique neighbour and its shortest periodic distance.
struct Pair
{
    int atom;
    int cell;
    double distance;
};

/// A batch of contractions sharing matrix dimensions.
template<class Device>
struct Strip
{
    int n;
    int k;
    int count;
    int tile;
    size_t first;
    std::vector<size_t> order;
    typename Device::Index slots;
    typename Device::Index atoms;
};

/// An owned atomic centre and all its directed interaction blocks.
template<class Device>
struct Star
{
    int atom;
    int leading;
    typename Device::Index left;
    typename Device::Index right;
    typename Device::Index blocks;
    std::deque<Strip<Device>> strips;
    typename Device::Buffer interaction;
    Row host_interaction;
    int width;
};

/// Local workspace for exchange and the reverse sweep at the last density.
template<class Device>
class SparseGrid : private Device::Blas
{
    using Buffer = typename Device::Buffer;
    std::vector<Samples> samples;
    std::deque<Star<Device>> stars;
    Buffer orbitals;
    std::vector<int> first;
    typename Device::Index offsets;
    Buffer ao[2];
    Buffer h;
    Buffer scratch;
    Buffer partial;
    Buffer adjoint;
    Buffer panel;
    Buffer pairs;
    Buffer neighbor;
    Buffer interaction_tile;
    size_t resident_words;
    size_t cached_words = 0;

  public:
    Graph graph;
    SparseGrid(const Shells& shells, std::vector<Samples>& basis, size_t cache_mb);
    /// Number of interaction bytes retained across SCF iterations.
    size_t cache_bytes() const { return cached_words * sizeof(double); }
    const Samples& site(int a) const { return samples.at(a); }
    /// Pack the interactions in the same order as the neighbour list.
    void store(int a, const std::vector<Pair>& neighbors, const Row& v);
    /// Replace symbolic graph indices with exchanged buffer offsets.
    void bind(const std::vector<int>& positions);
    /// Contract packed density blocks into the corresponding exchange slots.
    void exchange(const double* density, double* projected, size_t count, int spin);
    void exchange_star(const Star<Device>& star, double* density, Row* xbar, std::vector<Row>* vbar, Row* dot);
    /// Recompute one star and return sample, kernel and window derivatives.
    void reverse_star(int a, Row& xbar, std::vector<Row>& vbar, Row& dot);
};

template<class Device>
SparseGrid<Device>::SparseGrid(const Shells& shells, std::vector<Samples>& basis, size_t cache_mb) : graph(shells)
{
    constexpr size_t words_per_mib = (size_t(1) << 20) / sizeof(double);
    resident_words = Device::streaming && cache_mb ? checked_product(cache_mb, words_per_mib) : std::numeric_limits<size_t>::max();
    samples.swap(basis);
    Row packed;
    for (const Samples& s : samples)
    {
        if (s.rows < 1 || s.columns.empty() || s.phi.size() != s.rows * s.columns.size())
            throw std::invalid_argument("Sparse HSE orbital support");
        first.push_back(dimension(packed.size()));
        packed.insert(packed.end(), s.phi.begin(), s.phi.end());
        const int width = Device::padded(s.columns.size());
        packed.resize(first.back() + size_t(s.rows) * width);
    }
    orbitals.load(packed);
}

template<class Device>
void SparseGrid<Device>::store(int a, const std::vector<Pair>& neighbors, const Row& v)
{
    const int n = samples[a].rows;
    const int k = dimension(samples[a].columns.size());
    constexpr size_t contraction_words = size_t(8) << 20;
    using Shape = std::pair<int, int>;
    std::map<Shape, std::vector<size_t>> groups;
    std::vector<size_t> offset;
    size_t words = 0;
    for (size_t j = 0; j < neighbors.size(); ++j)
    {
        const Samples& s = samples.at(neighbors[j].atom);
        const int width = Device::padded(s.columns.size());
        groups[{s.rows, width}].push_back(j);
        offset.push_back(words);
        words += size_t(n) * s.rows;
    }
    if (words != v.size()) throw std::invalid_argument("Sparse HSE interaction dimensions");
    if (!words) return;
    stars.emplace_back();
    Star<Device>& star = stars.back();
    star.atom = a;
    std::unordered_map<int, int> slot;
    std::vector<int> right;
    Row packed;
    packed.reserve(words);
    for (const std::pair<const Shape, std::vector<size_t>>& group : groups)
    {
        star.strips.emplace_back();
        Strip<Device>& strip = star.strips.back();
        strip.n = group.first.first;
        strip.k = group.first.second;
        strip.count = dimension(group.second.size());
        strip.first = packed.size();
        strip.order = group.second;
        const size_t scratch_words = size_t(n + strip.n) * strip.k + size_t(n) * strip.n;
        const int limit = contraction_words / scratch_words;
        const int capacity = std::max(1, limit);
        strip.tile = std::min(strip.count, capacity);
        std::vector<int> starts;
        std::vector<int> slots;
        for (size_t j : group.second)
        {
            const Pair& p = neighbors[j];
            starts.push_back(first[p.atom]);
            const size_t end = offset[j] + size_t(n) * strip.n;
            packed.insert(packed.end(), v.begin() + offset[j], v.begin() + end);
            const size_t next = slots.size() + strip.k;
            for (int index : samples[p.atom].columns)
            {
                const int id = graph.shells.period.shift(index, p.cell);
                const int local = right.size();
                if (slot.emplace(id, local).second) right.push_back(id);
                slots.push_back(slot.at(id));
            }
            slots.resize(next, -1);
        }
        strip.slots.load(slots);
        strip.atoms.load(starts);
    }
    // Retain small stars without letting replicated interaction storage
    // set the peak device memory at large alpha.
    if (cached_words+words <= resident_words)
    {
        star.interaction.load(packed);
        cached_words += words;
    }
    else star.host_interaction.swap(packed);
    star.width = dimension(right.size());
    const Support left(graph.shells, samples[a].columns);
    const Support columns(graph.shells, right);
    const std::vector<int> indices = graph.connect(left, columns);
    star.leading = dimension(left.ids.size());
    star.left.load(left.orbitals);
    star.right.load(columns.orbitals);
    star.blocks.load(indices);
}

template<class Device>
void SparseGrid<Device>::bind(const std::vector<int>& positions)
{
    if (positions.size() != graph.pairs.size()) throw std::invalid_argument("Missing AO offsets");
    offsets.load(positions);
    graph.seal();
}

template<class Device>
void SparseGrid<Device>::reverse_star(int a, Row& xbar, std::vector<Row>& vbar, Row& dot)
{
    h.clear();
    for (Star<Device>& star : stars)
        if (star.atom == a)
        {
            // Sum same-spin products before the common shell and fit pullback.
            for (Buffer& channel : ao)
                if (channel.data) exchange_star(star,channel.data,&xbar,&vbar,&dot);
            // The final adjoint consumes each stored interaction exactly once.
            Row().swap(star.host_interaction);
            star.interaction.clear();
            return;
        }
    throw std::invalid_argument("Missing sparse HSE center");
}


// On each surviving row, (G + lambda D_s^-2) Z = Y. Differentiating
// only the diagonal avoids cancellation between the two Gram terms.
inline double scale_adjoint(const Row& z, const Row& dy, int i, int n, double s, double ridge)
{
    double product = 0.;
    for (size_t j = i; j < dy.size(); j += n) product += dy[j]*z[j];
    return 2.*ridge*product/(s*s*s);
}
}
}
#endif
