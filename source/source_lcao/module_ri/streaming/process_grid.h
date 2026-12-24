#ifndef ABACUS_RIRS_PROCESS_GRID_H
#define ABACUS_RIRS_PROCESS_GRID_H

#include "matrix_extent.h"
#include <cmath>
#include <vector>
#ifdef __MPI
#include <mpi.h>
#endif

namespace rirs
{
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
        sample_block = std::min(128, 1 + (samples - 1) / size);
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
        const size_t width = std::max<size_t>(1, 2048 / cycle) * cycle;
        return std::min<size_t>(columns, width);
    }

    // Bound the LP64 redistributor by global area, even within an individual tile.
    int transfer_width(int rows, int columns, int first) const
    {
        const int limit = std::min({2048, stripe(columns), INT_MAX / rows});
        const int aligned = limit / block * block;
        const int width = aligned ? aligned : std::min(limit, block - first % block);
        return std::min(width, columns - first);
    }

    // Map a local tile coordinate back to the global orbital or sample axis.
    int global(int local, int process, int processes) const
    {
        const size_t tile = size_t(local / block) * processes + process;
        return dimension(tile * block + local % block);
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
