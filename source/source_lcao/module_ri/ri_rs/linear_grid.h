#ifndef ABACUS_RIRS_LINEAR_GRID_H
#define ABACUS_RIRS_LINEAR_GRID_H

#include "distributed_matrix.h"
#include "linear_fock.h"
#include "local_domains.h"
#include <algorithm>
#include <vector>

namespace rirs
{
namespace linear
{
// Panels split the free index of each GEMM. Never split its summation
// dimension, including the transposed contraction in the ionic pass.
template <class Multiply>
void column_panels(
    const std::vector<int> &offsets,
    size_t begin,
    size_t end,
    int limit,
    Multiply multiply)
{
    for (size_t first = begin; first < end;)
    {
        size_t last = first + 1;
        while (last < end && offsets[last + 1] - offsets[first] <= limit)
        {
            ++last;
        }
        const int width = offsets[last] - offsets[first];
        multiply(first, last, width);
        first = last;
    }
}

template <class Multiply>
void ao_panels(const std::vector<int> &offsets, Multiply multiply)
{
    const int half = offsets.back() / 2 + offsets.back() % 2;
    const int limit = std::min(2048, half);
    const size_t count = offsets.size() - 1;
    column_panels(offsets, 0, count, limit, multiply);
}

// Limit host transfers to 128 MiB. A wider device panel reuses the same
// uploaded X chunks for multiple transfers without changing GEMM's K axis.
inline int transfer_columns(int rows) { return rows > 0 ? (1 << 24) / rows : 0; }

// Cache the exact support used by the density exchange and all three grid passes.
struct GridSupport
{
    int atom;
    Row points;
    double radius = 0.;
    LocalAOs rows;
    LocalAOs columns;

    GridSupport(int center, const LocalAOs& left, const LocalAOs& right) : atom(center), rows(left), columns(right) {}

    template <class Multiply>
    void device_panels(int m, Multiply multiply) const
    {
        const int height = rows.width();
        if (!height) return;
        const size_t capacity = std::min<size_t>(1u << 27, size_t(m) * m / 2);
        const int limit = static_cast<int>(capacity / height);
        const size_t count = columns.atoms.size();
        column_panels(columns.offsets, 0, count, limit, multiply);
    }

    void upload(const DensityBlocks& d, size_t first, size_t last, Buffer& device) const
    {
        const int height = rows.width();
        const int limit = transfer_columns(height);
        const size_t count = size_t(height) * (columns.offsets[last] - columns.offsets[first]);
        device.reserve(count);
        Row panel;
        column_panels(columns.offsets, first, last, limit, [&](size_t begin, size_t end, int width) {
            d.pack(rows.atoms, rows.offsets, columns.atoms, columns.offsets, begin, end, panel);
            double* dst = device.data + size_t(height) * (columns.offsets[begin] - columns.offsets[first]);
            const size_t length = size_t(height) * width;
            distributed::upload(dst, panel.data(), length);
        });
    }
};

void prepare_grid(const Geometry& g, double cutoff, const LinearLayout& layout, const SparseX& sx,
                  std::vector<GridSupport>& cache, AtomPairs& products);
} // namespace linear
} // namespace rirs
#endif
