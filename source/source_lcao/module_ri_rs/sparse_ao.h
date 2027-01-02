#ifndef ABACUS_RIRS_SPARSE_AO_H
#define ABACUS_RIRS_SPARSE_AO_H

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>
#ifdef __MPI
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#endif
#include <array>
#include <unordered_map>

namespace rirs
{
using RealArray = std::vector<double>;

static_assert(sizeof(std::size_t) >= 8, "RI-RS requires 64-bit matrix indexing");

// Multiply independent extents before allocating a buffer or converting to bytes.
inline std::size_t checked_product(std::size_t count, std::size_t stride)
{
    if (stride && count > std::numeric_limits<std::size_t>::max() / stride)
        throw std::overflow_error("RI-RS buffer size exceeds address space");
    return count * stride;
}
// Check a single axis at LP64 BLACS, local solver and quadrature boundaries.
inline int dimension(std::size_t length)
{
    if (length > INT_MAX) throw std::overflow_error("RI-RS matrix dimension exceeds INT_MAX");
    return static_cast<int>(length);
}

// Split consecutive elements without narrowing a total count or splitting a complex pair.
template<class Operation>
void matrix_chunks(std::size_t count, int components, Operation operation)
{
    if (components <= 0) throw std::invalid_argument("RI-RS invalid component count");
    const std::size_t limit = INT_MAX / components;
    for (std::size_t first = 0; first < count;)
    {
        const std::size_t remaining = count - first;
        const int length = static_cast<int>(std::min(limit, remaining));
        operation(first, length);
        first += length;
    }
}

#ifdef __MPI
// Parallel_Common represents complex doubles as pairs of MPI doubles.
template<class T>
void sum_matrix(T* values, std::size_t count, MPI_Comm comm)
{
    static_assert(sizeof(T) == sizeof(double) || sizeof(T) == 2 * sizeof(double), "RI-RS double precision");
    constexpr int components = sizeof(T) / sizeof(double);
    matrix_chunks(count, components, [&](std::size_t first, int length) {
        T* chunk = values + first;
        Parallel_Common::reduce_data(chunk, length, comm);
    });
}
#endif

namespace sparse
{
/// Cyclic BvK translations of cell and orbital indices.
struct BvkPeriod
{
    int nao_cell;
    std::array<int,3> shape;

    int combine(int cell_i, int cell_j, int sign) const
    {
        if (!cell_j) return cell_i;
        int stride = 1;
        int cell = 0;
        for (int d = 2; d >= 0; --d)
        {
            const int n = shape[d];
            cell += stride * ((cell_i % n + n + sign * (cell_j % n)) % n);
            cell_i /= n;
            cell_j /= n;
            stride *= n;
        }
        return cell;
    }

    int add(int cell_i, int cell_j) const
    {
        constexpr int forward = 1;
        return combine(cell_i,cell_j,forward);
    }
    int delta(int cell_i, int cell_j) const
    {
        constexpr int backward = -1;
        return combine(cell_i,cell_j,backward);
    }
    int shift(int index, int cell) const
    {
        const int origin = index / nao_cell;
        const int next = add(origin, cell);
        return index % nao_cell + nao_cell * next;
    }
};

/// Split each atomic shell only at boundaries of the KS block-cyclic distribution.
struct AoTile
{
    int atom;
    int begin;
    int width;
};

/// Directed pair of shell ao_tiles and the relative cell of the second piece.
struct AOPair
{
    int i;
    int j;
    int cell;
};

/// Map atomic orbitals to contiguous ao_tiles and their KS process-grid owners.
struct AoTiling
{
    BvkPeriod period;
    std::vector<AoTile> ao_tiles;
    std::vector<int> shell;
    std::vector<int> first;
    int nb;
    int nr;
    int nc;

    AoTiling(const BvkPeriod& bvk, const std::vector<int>& ao, int block, int rows, int cols)
        : period(bvk), first(ao), nb(block), nr(rows), nc(cols)
    {
        const bool bad_range = ao.front() || ao.back() != bvk.nao_cell;
        if (bad_range || nb <= 0) throw std::invalid_argument("AO block geometry");
        for (int atom = 0; atom + 1 < int(ao.size()); ++atom)
            for (int j = ao[atom]; j < ao[atom+1]; )
            {
                const int atom_left = ao[atom+1]-j;
                const int block_left = nb-j%nb;
                const int width = std::min(atom_left,block_left);
                shell.insert(shell.end(), width, ao_tiles.size());
                ao_tiles.push_back({atom, j, width});
                j += width;
            }
    }

    int owner(const AOPair& ao_pair) const
    {
        return (ao_tiles[ao_pair.i].begin/nb % nr)*nc + ao_tiles[ao_pair.j].begin/nb % nc;
    }

    int tile_elems(const AOPair& ao_pair) const { return ao_tiles[ao_pair.i].width * ao_tiles[ao_pair.j].width; }

    AOPair opposite(const AOPair& ao_pair) const
    {
        constexpr int home_cell = 0;
        const int r = period.delta(home_cell, ao_pair.cell);
        return {ao_pair.j, ao_pair.i, r};
    }
};

/// Columns of X are complete contiguous shells, possibly shifted and reordered.
/// For each AO store its shell number in this list, offset and leading dimension.
struct AoSupport
{
    std::vector<int> ids;
    std::vector<int> orbitals;
    AoSupport(const AoTiling& s, const std::vector<int>& columns)
    {
        const int nao_cell = s.period.nao_cell;
        for (size_t j = 0; j < columns.size(); )
        {
            const int col = columns[j];
            const AoTile& ao_tile = s.ao_tiles[s.shell[col % nao_cell]];
            const int slot = ids.size();
            ids.push_back(col);
            if (ao_tile.begin != col % nao_cell || j + ao_tile.width > columns.size())
                throw std::invalid_argument("Incomplete atomic support");
            for (int i = 0; i < ao_tile.width; ++i)
            {
                if (columns[j++] != col + i) throw std::invalid_argument("Unordered atomic support");
                orbitals.push_back(slot);
                orbitals.push_back(i);
                orbitals.push_back(ao_tile.width);
            }
        }
    }
};

/// Deduplicate sparse blocks, retaining the first insertion order.
struct AoGraph
{
    const AoTiling& shells;
    std::vector<AOPair> pairs;
    std::unordered_map<int,std::unordered_map<size_t,int>> neighbors;

    explicit AoGraph(const AoTiling& s) : shells(s) {}

    int insert(const AOPair& ao_pair)
    {
        const size_t pair_id = ao_pair.j + shells.ao_tiles.size() * ao_pair.cell;
        const int next = pairs.size();
        const std::pair<std::unordered_map<size_t,int>::iterator,bool> added = neighbors[ao_pair.i].emplace(pair_id,next);
        if (added.second) pairs.push_back(ao_pair);
        return added.first->second;
    }

    /// Return block indices in column-major support order.
    std::vector<int> connect(const AoSupport& left, const AoSupport& right)
    {
        const BvkPeriod& bvk = shells.period;
        const int nao_cell = bvk.nao_cell;
        std::vector<int> indices;
        const size_t npairs = left.ids.size()*right.ids.size();
        indices.reserve(npairs);
        for (int v : right.ids)
            for (int u : left.ids)
            {
                const int bra_cell = u/nao_cell;
                const int ket_cell = v/nao_cell;
                const int t = bvk.delta(ket_cell,bra_cell);
                const AOPair ao_pair{shells.shell[u%nao_cell], shells.shell[v%nao_cell], t};
                const int id = insert(ao_pair);
                indices.push_back(id);
            }
        return indices;
    }

    void seal() { neighbors.clear(); }
};
}
}
#endif
