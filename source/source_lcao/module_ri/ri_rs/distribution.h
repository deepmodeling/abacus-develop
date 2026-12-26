#ifndef ABACUS_RIRS_DISTRIBUTION_H
#define ABACUS_RIRS_DISTRIBUTION_H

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

/// Sum independent double-precision workspace extents without wrapping.
inline size_t sampling_sum(std::initializer_list<size_t> counts)
{
    size_t total = 0;
    for (size_t count : counts)
    {
        if (count > std::numeric_limits<size_t>::max() - total)
            throw std::overflow_error("RI-RS sampling workspace overflow");
        total += count;
    }
    return total;
}

/// Fit as many sampling points as possible, retaining short tails.
inline int sampling_capacity(size_t budget, size_t fixed, size_t per_point, int maximum)
{
    if (maximum <= 0 || !per_point) throw std::invalid_argument("RI-RS invalid tile extent");
    if (budget < fixed || budget - fixed < per_point) throw std::bad_alloc();
    constexpr int alignment = 64;
    const int points = std::min<size_t>(maximum, (budget - fixed) / per_point);
    return points >= alignment ? (points / alignment) * alignment : points;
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

// Sum the disjoint Fourier blocks on the BLACS world grid.
inline void sum_blocks(double* values, std::size_t count)
{
    matrix_chunks(count, 1, [&](std::size_t first, int length) {
        double* chunk = values + first;
        Parallel_Reduce::reduce_all(chunk, length);
    });
}

// Broadcast the stored exchange operator in MPI-sized pieces.
inline void broadcast_matrix(double* values, std::size_t count, MPI_Comm comm)
{
    matrix_chunks(count, 1, [&](std::size_t first, int length) {
        double* chunk = values + first;
        Parallel_Common::bcast_data(chunk, length, comm);
    });
}
#endif

namespace distributed
{
// Row-major BLACS geometry shared by the fit and both reciprocal projections.
struct ProcessGrid
{
#ifdef __MPI
    MPI_Comm comm = MPI_COMM_WORLD;
#endif
    int rank;
    int size;
    int nr;
    int nc;
    int ir;
    int ic;
    int block;
    int local_block;
    int sample_block;

    ProcessGrid(int process, int ranks, int samples, int auxiliary) : rank(process), size(ranks)
    {
        if (size < 1 || rank < 0 || rank >= size || samples < 1 || auxiliary < 1)
            throw std::invalid_argument("RI-RS invalid process grid or empty global basis");
        // Match Parallel_Blkcyclic::init_grid without creating a BLACS context in projection kernels.
        nr = static_cast<int>(std::sqrt(double(size)));
        while (size % nr) --nr;
        nc = size / nr;
        ir = rank / nc;
        ic = rank % nc;
        // Use square tiles for POTRF. Avoid tiny BLAS tiles on short axes.
        local_block = std::max(samples, auxiliary);
        block = 512;
        const int extent = std::min(samples, auxiliary) / nc;
        while (block > 64 && block > extent) block /= 2;
        const int per_rank = 1 + (samples - 1) / size;
        sample_block = std::min(128, per_rank);
    }

    // Staging must stay bounded even when a local solver owns one dense tile.
    int panel_width(int columns) const
    {
        return std::min({512, block, columns});
    }

    // A panel that restarts column ownership must span complete process-column cycles.
    int stripe(int columns) const
    {
        const size_t cycle = size_t(block) * nc;
        const size_t cycles = 2048 / cycle;
        const size_t width = std::max<size_t>(1, cycles) * cycle;
        return std::min<size_t>(columns, width);
    }

    // Bound the LP64 redistributor by global area, even within an individual tile.
    int transfer_width(int rows, int columns, int first) const
    {
        const int panel = stripe(columns);
        const int max_cols = INT_MAX / rows;
        const int limit = std::min({2048, panel, max_cols});
        const int aligned = limit / block * block;
        const int in_block = block - first % block;
        const int width = aligned ? aligned : std::min(limit, in_block);
        const int remaining = columns - first;
        return std::min(width, remaining);
    }

    // Map a local tile coordinate back to the global orbital or sample axis.
    int global(int local, int process, int processes) const
    {
        const size_t tile = size_t(local / block) * processes + process;
        const size_t index = tile * block + local % block;
        return dimension(index);
    }

    // Locate a diagonal entry in the tile owning its column.
    int local_row(int index) const
    {
        if (index / block % nr != ir) return -1;
        return index / block / nr * block + index % block;
    }

    // Count the local prefix in a block-cyclic axis with source process zero.
    static int prefix(int length, int tile, int process, int processes)
    {
        const int blocks = length / tile;
        const int last = blocks % processes;
        const int tail = process < last ? tile : (process == last ? length % tile : 0);
        return blocks / processes * tile + tail;
    }

    // Return the ordered global row IDs in this rank's quadrature slab.
    std::vector<int> sampling_rows(int n) const
    {
        const int count = prefix(n, sample_block, rank, size);
        std::vector<int> rows(count);
        for (int i = 0; i < count; ++i)
            rows[i] = (i / sample_block * size + rank) * sample_block + i % sample_block;
        return rows;
    }
};
} // namespace distributed
} // namespace rirs
#endif
