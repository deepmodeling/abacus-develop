#ifndef RIRS_SAMPLE_ROWS_H
#define RIRS_SAMPLE_ROWS_H

#include "grid.h"
#include "matrix_extent.h"
#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace rirs
{
constexpr size_t direct_points = 4096;
inline int sample_batch_count(size_t rows, int m, int p, size_t available)
{
    if (!rows) return 0;
    // The direct pass over displaced sites precedes the adaptive folded
    // tiles. Allow for both directions and a packed copy of all AO columns.
    const size_t fixed = direct_points * (size_t(m) + p);
    const size_t per_row = size_t(3) * m + p + 2 * direct_points;
    const size_t margin = size_t(1) << 30;
    const size_t budget = available > margin ? (available - margin) / sizeof(double) : 0;
    if (budget < fixed + per_row) throw std::bad_alloc();
    const size_t limit = (budget - fixed) / per_row;
    return dimension(1 + (rows - 1) / limit);
}

// Column-major XD has m columns on entry to the forward integral, and
// m+p columns on return to the quadrature. Each slice keeps its row IDs.
template<class Integrate>
void sample_in_batches(const Row& xd, const std::vector<int>& rows, Row& result,
                       int batches, Integrate integrate)
{
    const size_t local = rows.size();
    if (!local) return;
    if (batches < 1 || size_t(batches) > local || xd.size() % local || result.size() % local)
        throw std::invalid_argument("invalid sample row slices");
    if (batches == 1)
    {
        integrate(xd, rows, result);
        return;
    }
    const size_t inputs = xd.size() / local;
    const size_t outputs = result.size() / local;
    Row sample;
    Row integral;
    for (int batch = 0; batch < batches; ++batch)
    {
        const size_t start = local * batch / batches;
        const size_t end = local * (batch + 1) / batches;
        const size_t length = end - start;
        std::vector<int> ids(rows.begin() + start, rows.begin() + end);
        sample.resize(length * inputs);
        integral.assign(length * outputs, 0.);
        #pragma omp parallel for
        for (size_t j = 0; j < inputs; ++j)
        {
            std::copy_n(xd.data() + local * j + start, length, sample.data() + length * j);
        }
        integrate(sample, ids, integral);
        #pragma omp parallel for
        for (size_t j = 0; j < outputs; ++j)
        {
            std::copy_n(integral.data() + length * j, length, result.data() + local * j + start);
        }
    }
}
}
#endif
