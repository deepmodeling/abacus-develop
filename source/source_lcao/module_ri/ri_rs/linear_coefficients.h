#ifndef ABACUS_RIRS_LINEAR_COEFFICIENTS_H
#define ABACUS_RIRS_LINEAR_COEFFICIENTS_H

#include "linear_blocks.h"
#include "local_domains.h"
#include <functional>

namespace rirs
{
namespace linear
{
// The diagonal coefficient blocks have exactly one PCG owner each.
// Keep the right-hand side local and communicate only one panel at a time.
struct CoefficientPanels
{
    static size_t owned_count(const LinearLayout& layout)
    {
        size_t count = 0;
        for (int b : layout.local_blocks)
        {
            count += layout.c_offsets[b + 1] - layout.c_offsets[b];
        }
        return count;
    }

    template <class Process>
    static void visit(const LinearLayout &layout, Process process)
    {
        size_t local = 0;
        size_t position = 0;
        const size_t cap = 1u << 20;
        for (size_t start = 0; start < layout.c_total; start += cap)
        {
            const size_t remaining = layout.c_total - start;
            const size_t length = std::min(cap, remaining);
            const size_t end = start + length;
            const std::function<void(double *, double *, bool)> transfer =
                [&](double *panel, double *owned, bool gather)
            {
                while (local < layout.local_blocks.size())
                {
                    const int b = layout.local_blocks[local];
                    const size_t first = std::max(start, layout.c_offsets[b]);
                    if (first >= end)
                    {
                        break;
                    }
                    const size_t last = std::min(end, layout.c_offsets[b + 1]);
                    const size_t count = last - first;
                    double *block = panel + (first - start);
                    if (gather)
                    {
                        std::copy_n(owned + position, count, block);
                    }
                    else
                    {
                        std::copy_n(block, count, owned + position);
                    }
                    position += count;
                    if (last < layout.c_offsets[b + 1])
                    {
                        break;
                    }
                    ++local;
                }
            };
            process(start, length, transfer);
        }
    }

    template <class Fetch>
    static void reduce_y(
        const LinearLayout &layout,
        MPI_Comm comm,
        Fetch fetch,
        Row &y)
    {
        const size_t count = owned_count(layout);
        y.resize(count);
        Row panel;
        visit(
            layout,
            [&](size_t first, size_t length, const std::function<void(double *, double *, bool)> &transfer)
            {
                panel.resize(length);
                fetch(first, length, panel.data());
                sum_matrix(panel.data(), length, comm);
                transfer(panel.data(), y.data(), false);
            });
    }

    template <class Consume>
    static void gather(
        const LinearLayout &layout,
        MPI_Comm comm,
        Row &owned,
        Consume consume)
    {
        Row panel;
        visit(
            layout,
            [&](size_t first, size_t length, const std::function<void(double *, double *, bool)> &transfer)
            {
                panel.assign(length, 0.0);
                transfer(panel.data(), owned.data(), true);
                sum_matrix(panel.data(), length, comm);
                consume(first, length, panel.data());
            });
    }

    static void publish(
        const LinearLayout &layout,
        MPI_Comm comm,
        Row &owned,
        NodeValues &c)
    {
        c.publish(
            layout.c_total, comm,
            [&](double *out, int rank, int ranks)
            {
                int owner = 0;
                gather(
                    layout, comm, owned,
                    [&](size_t first, size_t length, const double *panel)
                    {
                        if (rank == owner)
                        {
                            std::copy_n(panel, length, out + first);
                        }
                        owner = (owner + 1) % ranks;
                    });
            });
    }
};
} // namespace linear
} // namespace rirs
#endif
