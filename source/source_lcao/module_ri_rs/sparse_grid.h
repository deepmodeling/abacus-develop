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
struct AoSamples
{
    int rows = 0;
    std::vector<int> columns;
    RealArray phi;
};

/// Unique neighbour and its shortest periodic distance.
struct ImagePair
{
    int atom;
    int cell;
    double distance;
};

/// A batch of contractions sharing matrix dimensions.
template<class Device>
struct PairBatch
{
    int nfit_j;
    int nao_pad;
    int count;
    int tile;
    size_t first;
    std::vector<size_t> order;
    typename Device::Index slots;
    typename Device::Index phi_offsets;
};

/// An owned atomic centre and all its directed interaction blocks.
template<class Device>
struct AtomStar
{
    int atom;
    int leading;
    typename Device::Index left;
    typename Device::Index right;
    typename Device::Index ao_pair_ids;
    std::deque<PairBatch<Device>> batches;
    typename Device::Buffer interaction;
    RealArray host_v;
    int width;
};

/// Local workspace for exchange and the reverse sweep at the last density.
template<class Device>
class FockGrid : private Device::Blas
{
    using Buffer = typename Device::Buffer;
    std::vector<AoSamples> samples;
    std::deque<AtomStar<Device>> stars;
    Buffer orbitals;
    std::vector<int> first;
    typename Device::Index offsets;
    Buffer spin_dm[2];
    Buffer fock_r;
    Buffer ao_panel;
    Buffer xd_panel;
    Buffer xd_adj;
    Buffer pair_xd;
    Buffer pair_rho;
    Buffer pair_phi;
    Buffer v_tile;
    size_t resident_elems;
    size_t cached_elems = 0;

  public:
    AoGraph ao_graph;
    FockGrid(const AoTiling& shells, std::vector<AoSamples>& basis, size_t cache_mib);
    /// Number of interaction bytes retained across SCF iterations.
    size_t cache_bytes() const { return cached_elems * sizeof(double); }
    const AoSamples& site(int iat) const { return samples.at(iat); }
    /// Pack the interactions in the same order as the neighbour list.
    void store(int iat, const std::vector<ImagePair>& neighbors, const RealArray& v);
    /// Replace symbolic ao_graph indices with exchanged buffer offsets.
    void bind_dm_offsets(const std::vector<int>& positions);
    /// Contract packed density blocks into the corresponding exchange slots.
    void build_fock(const double* density, double* projected, size_t count, int spin);
    void fock_star(const AtomStar<Device>& star, double* density, RealArray* xbar, std::vector<RealArray>* vbar, RealArray* dot);
    /// Recompute one star and return sample, kernel and window derivatives.
    void star_adjoint(int iat, RealArray& xbar, std::vector<RealArray>& vbar, RealArray& dot);
};

template<class Device>
FockGrid<Device>::FockGrid(const AoTiling& shells, std::vector<AoSamples>& basis, size_t cache_mib) : ao_graph(shells)
{
    constexpr size_t elems_per_mib = (size_t(1) << 20) / sizeof(double);
    resident_elems = std::numeric_limits<size_t>::max();
    if (Device::streaming && cache_mib) resident_elems = checked_product(cache_mib, elems_per_mib);
    samples.swap(basis);
    RealArray packed;
    for (const AoSamples& s : samples)
    {
        const bool empty_basis = s.rows < 1 || s.columns.empty();
        const size_t nao = s.columns.size();
        if (empty_basis || s.phi.size() != s.rows * nao)
            throw std::invalid_argument("Sparse HSE orbital support");
        const size_t packed_elems = packed.size();
        const int phi_start = dimension(packed_elems);
        first.push_back(phi_start);
        packed.insert(packed.end(), s.phi.begin(), s.phi.end());
        const int width = Device::padded(nao);
        const size_t phi_end = phi_start + size_t(s.rows) * width;
        packed.resize(phi_end);
    }
    orbitals.load(packed);
}

template<class Device>
void FockGrid<Device>::store(int iat, const std::vector<ImagePair>& neighbors, const RealArray& v)
{
    const int n = samples[iat].rows;
    constexpr size_t max_tile_elems = size_t(8) << 20;
    using PairShape = std::pair<int, int>;
    std::map<PairShape, std::vector<size_t>> groups;
    std::vector<size_t> offset;
    size_t v_elems = 0;
    for (size_t j = 0; j < neighbors.size(); ++j)
    {
        const AoSamples& s = samples.at(neighbors[j].atom);
        const int width = Device::padded(s.columns.size());
        groups[{s.rows, width}].push_back(j);
        offset.push_back(v_elems);
        v_elems += size_t(n) * s.rows;
    }
    if (v_elems != v.size()) throw std::invalid_argument("Sparse HSE interaction dimensions");
    if (!v_elems) return;
    stars.emplace_back();
    AtomStar<Device>& star = stars.back();
    star.atom = iat;
    std::unordered_map<int, int> slot;
    std::vector<int> right;
    RealArray packed;
    packed.reserve(v_elems);
    for (const std::pair<const PairShape, std::vector<size_t>>& group : groups)
    {
        star.batches.emplace_back();
        PairBatch<Device>& batch = star.batches.back();
        batch.nfit_j = group.first.first;
        batch.nao_pad = group.first.second;
        batch.count = dimension(group.second.size());
        batch.first = packed.size();
        batch.order = group.second;
        const size_t scratch_elems = size_t(n + batch.nfit_j) * batch.nao_pad + size_t(n) * batch.nfit_j;
        const int limit = max_tile_elems / scratch_elems;
        constexpr int min_batch = 1;
        const int capacity = std::max(min_batch, limit);
        batch.tile = std::min(batch.count, capacity);
        std::vector<int> phi_offsets;
        std::vector<int> slots;
        for (size_t j : group.second)
        {
            const ImagePair& image_pair = neighbors[j];
            phi_offsets.push_back(first[image_pair.atom]);
            const size_t end = offset[j] + size_t(n) * batch.nfit_j;
            const RealArray::const_iterator v_begin = v.begin() + offset[j];
            const RealArray::const_iterator v_end = v.begin() + end;
            packed.insert(packed.end(), v_begin, v_end);
            const size_t next = slots.size() + batch.nao_pad;
            for (int index : samples[image_pair.atom].columns)
            {
                const int id = ao_graph.shells.period.shift(index, image_pair.cell);
                const int local = right.size();
                if (slot.emplace(id, local).second) right.push_back(id);
                slots.push_back(slot.at(id));
            }
            constexpr int missing_col = -1;
            slots.resize(next, missing_col);
        }
        batch.slots.load(slots);
        batch.phi_offsets.load(phi_offsets);
    }
    // Retain small stars without letting replicated interaction storage
    // set the peak device memory at large alpha.
    if (cached_elems+v_elems <= resident_elems)
    {
        star.interaction.load(packed);
        cached_elems += v_elems;
    }
    else star.host_v.swap(packed);
    star.width = dimension(right.size());
    const AoSupport left(ao_graph.shells, samples[iat].columns);
    const AoSupport columns(ao_graph.shells, right);
    const std::vector<int> indices = ao_graph.connect(left, columns);
    star.leading = dimension(left.ids.size());
    star.left.load(left.orbitals);
    star.right.load(columns.orbitals);
    star.ao_pair_ids.load(indices);
}

template<class Device>
void FockGrid<Device>::bind_dm_offsets(const std::vector<int>& positions)
{
    if (positions.size() != ao_graph.pairs.size()) throw std::invalid_argument("Missing AO offsets");
    offsets.load(positions);
    ao_graph.seal();
}

template<class Device>
void FockGrid<Device>::star_adjoint(int iat, RealArray& xbar, std::vector<RealArray>& vbar, RealArray& dot)
{
    fock_r.clear();
    for (AtomStar<Device>& star : stars)
        if (star.atom == iat)
        {
            // Sum same-spin products before the common shell and fit pullback.
            for (Buffer& channel : spin_dm)
                if (channel.ptr) fock_star(star,channel.ptr,&xbar,&vbar,&dot);
            // The final adjoint consumes each stored interaction exactly once.
            RealArray().swap(star.host_v);
            star.interaction.clear();
            return;
        }
    throw std::invalid_argument("Missing sparse HSE center");
}


// On each surviving row, (G + lambda D_s^-2) Z = Y. Differentiating
// only the diagonal avoids cancellation between the two Gram terms.
inline double scale_adjoint(const RealArray& z, const RealArray& dy, int i, int n, double s, double ridge)
{
    double product = 0.;
    for (size_t j = i; j < dy.size(); j += n) product += dy[j]*z[j];
    return 2.*ridge*product/(s*s*s);
}
}
}
#endif
