#ifndef ABACUS_RIRS_DIRECT_GRID_H
#define ABACUS_RIRS_DIRECT_GRID_H

#include "distribution.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_device.h"

namespace rirs
{
// Consecutive slabs in owner order. Within a slab the original block-cyclic
// ordering is preserved. No global row permutation or replicated Y is needed.
struct DirectGrid
{
    const distributed::ProcessGrid& grid;
    MPI_Comm comm;
    std::vector<int> offsets;
    int width;
    int inputs;
    int outputs;

    DirectGrid(const distributed::ProcessGrid& shape, MPI_Comm group, int n, int m, int p,
               int capacity, bool reverse, bool ionic) : grid(shape), comm(group)
    {
        inputs = reverse ? dimension(size_t(m) + p) : m;
        outputs = ionic ? 0 : (reverse ? m : p);
        offsets.push_back(0);
        for (int r = 0; r < grid.size; ++r)
        {
            const int count = grid.prefix(n, grid.sample_block, r, grid.size);
            const int end = offsets.back() + count;
            offsets.push_back(end);
        }
        // Bound host staging and keep all collective lengths representable.
        const size_t elements = (size_t(1) << 30) / sizeof(double);
        const size_t limit = elements / (size_t(inputs) + outputs);
        const int half = 1 + (n - 1) / 2;
        width = std::min<size_t>({limit, size_t(capacity), size_t(half)});
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("rirs", comm);
        Parallel::reduce_min(width, world);
        if (!width) throw std::bad_alloc();
    }

    // The same communication order applies on ranks with no centres or no rows.
    // Forward and reverse share the transpose of this exchange. Ionic derivatives
    // stay local until differentiate() sums the force and virial contributions.
    template<class Integral>
    void integrate(int nat, const Row& xd, Row& local, Integral integral) const
    {
        Row slab;
        Row partial;
        Row buffer;
        const int n = offsets.back();
        const int panels = 1 + (n - 1) / width;
        for (int first_atom = 0; first_atom < nat; first_atom += grid.size)
        {
            const int atom = first_atom + grid.rank;
            // Sweep in alternating directions. The last panel of one centre
            // is the first of the next, so both accumulate into one reduction.
            const bool descending = (first_atom / grid.size) % 2;
            for (int step = 0; step < panels; ++step)
            {
                const int panel = descending ? panels - 1 - step : step;
                const int first = size_t(n) * panel / panels;
                const int end = size_t(n) * (panel + 1) / panels;
                const int rows = end - first;
                if (step || !first_atom)
                {
                    slab.resize(size_t(rows) * inputs);
                    partial.assign(size_t(rows) * outputs, 0.);
                    exchange(first, end, xd, slab, buffer, nullptr);
                }
                if (atom < nat) integral(atom, rows, slab, partial);
                const bool carry = step + 1 == panels && first_atom + grid.size < nat;
                if (!outputs || carry) continue;
                exchange(first, end, xd, partial, buffer, &local);
            }
        }
    }

  private:
    void exchange(int first, int end, const Row& xd, Row& slab, Row& buffer, Row* result) const
    {
        const int columns = result ? outputs : inputs;
        for (int root = 0; root < grid.size; ++root)
        {
            const int start = std::max(first, offsets[root]);
            const int count = std::min(end, offsets[root + 1]) - start;
            if (count <= 0) continue;
            const int length = count * columns;
            const int owned = offsets[root + 1] - offsets[root];
            const int rows = end - first;
            const int i = start - offsets[root];
            const int j = start - first;
            buffer.resize(length);
            if (result || grid.rank == root)
            {
                const double* source = result ? slab.data() + j : xd.data() + i;
                const int stride = result ? rows : owned;
                #pragma omp parallel for
                for (int k = 0; k < columns; ++k)
                    std::copy_n(source + size_t(k) * stride, count, buffer.data() + size_t(k) * count);
            }
            if (!result)
            {
                Parallel_Common::bcast_data(buffer.data(), length, comm, root);
                #pragma omp parallel for
                for (int k = 0; k < columns; ++k)
                    std::copy_n(buffer.data() + size_t(k) * count, count, slab.data() + size_t(k) * rows + j);
                continue;
            }
            Parallel_Common::reduce_data_to_root(buffer.data(), length, comm, root);
            if (grid.rank != root) continue;
            #pragma omp parallel for
            for (int k = 0; k < columns; ++k)
            {
                double* target = result->data() + size_t(k) * owned + i;
                const double* from = buffer.data() + size_t(k) * count;
                for (int a = 0; a < count; ++a) target[a] += from[a];
            }
        }
    }
};
}
#endif
