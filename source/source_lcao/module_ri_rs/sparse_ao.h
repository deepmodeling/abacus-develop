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
using Row = std::vector<double>;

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
struct Period
{
    int m;
    std::array<int,3> shape;

    int combine(int a, int b, int sign) const
    {
        if (!b) return a;
        int stride = 1;
        int cell = 0;
        for (int d = 2; d >= 0; --d)
        {
            const int n = shape[d];
            cell += stride * ((a % n + n + sign * (b % n)) % n);
            a /= n;
            b /= n;
            stride *= n;
        }
        return cell;
    }

    int add(int a, int b) const { return combine(a, b, 1); }
    int delta(int a, int b) const { return combine(a, b, -1); }
    int shift(int index, int cell) const
    {
        const int next = add(index / m, cell);
        return index % m + m * next;
    }
};

/// Split each atomic shell only at boundaries of the KS block-cyclic distribution.
struct Shell
{
    int atom;
    int begin;
    int width;
};

/// Directed pair of shell pieces and the relative cell of the second piece.
struct AOPair
{
    int i;
    int j;
    int cell;
};

/// Map atomic orbitals to contiguous pieces and their KS process-grid owners.
struct Shells
{
    Period period;
    std::vector<Shell> pieces;
    std::vector<int> shell;
    std::vector<int> first;
    int nb;
    int nr;
    int nc;

    Shells(const Period& p, const std::vector<int>& ao, int block, int rows, int cols)
        : period(p), first(ao), nb(block), nr(rows), nc(cols)
    {
        if (ao.front() || ao.back() != p.m || nb <= 0) throw std::invalid_argument("AO block geometry");
        for (int atom = 0; atom + 1 < int(ao.size()); ++atom)
            for (int j = ao[atom]; j < ao[atom+1]; )
            {
                const int width = std::min(ao[atom+1]-j, nb-j%nb);
                shell.insert(shell.end(), width, pieces.size());
                pieces.push_back({atom, j, width});
                j += width;
            }
    }

    int owner(const AOPair& p) const
    {
        return (pieces[p.i].begin/nb % nr)*nc + pieces[p.j].begin/nb % nc;
    }

    int words(const AOPair& p) const { return pieces[p.i].width * pieces[p.j].width; }

    AOPair opposite(const AOPair& p) const
    {
        const int r = period.delta(0, p.cell);
        return {p.j, p.i, r};
    }
};

/// Columns of X are complete contiguous shells, possibly shifted and reordered.
/// For each AO store its shell number in this list, offset and leading dimension.
struct Support
{
    std::vector<int> ids;
    std::vector<int> orbitals;
    Support(const Shells& s, const std::vector<int>& columns)
    {
        const int m = s.period.m;
        for (size_t j = 0; j < columns.size(); )
        {
            const int col = columns[j];
            const Shell& part = s.pieces[s.shell[col % m]];
            const int slot = ids.size();
            ids.push_back(col);
            if (part.begin != col % m || j + part.width > columns.size())
                throw std::invalid_argument("Incomplete atomic support");
            for (int i = 0; i < part.width; ++i)
            {
                if (columns[j++] != col + i) throw std::invalid_argument("Unordered atomic support");
                orbitals.push_back(slot);
                orbitals.push_back(i);
                orbitals.push_back(part.width);
            }
        }
    }
};

/// Deduplicate sparse blocks, retaining the first insertion order.
struct Graph
{
    const Shells& shells;
    std::vector<AOPair> pairs;
    std::unordered_map<int,std::unordered_map<size_t,int>> neighbors;

    explicit Graph(const Shells& s) : shells(s) {}

    int insert(const AOPair& p)
    {
        const size_t key = p.j + shells.pieces.size() * p.cell;
        const int next = pairs.size();
        const std::pair<std::unordered_map<size_t,int>::iterator,bool> added = neighbors[p.i].emplace(key,next);
        if (added.second) pairs.push_back(p);
        return added.first->second;
    }

    /// Return block indices in column-major support order.
    std::vector<int> connect(const Support& left, const Support& right)
    {
        const Period& bvk = shells.period;
        const int m = bvk.m;
        std::vector<int> indices;
        indices.reserve(left.ids.size()*right.ids.size());
        for (int v : right.ids)
            for (int u : left.ids)
            {
                const int t = bvk.delta(v/m, u/m);
                const AOPair p{shells.shell[u%m], shells.shell[v%m], t};
                const int id = insert(p);
                indices.push_back(id);
            }
        return indices;
    }

    void seal() { neighbors.clear(); }
};
}
}
#endif
