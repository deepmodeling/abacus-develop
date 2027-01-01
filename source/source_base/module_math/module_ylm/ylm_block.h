#ifndef MODULE_BASE_YLM_BLOCK_H
#define MODULE_BASE_YLM_BLOCK_H

#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
constexpr int block_width = 16;

// Keep rows of consecutive points together even for a large channel stride.
template <typename Output>
void block_values(
    int lmax,
    std::size_t stride,
    const double u[3][block_width],
    Output *out,
    const harmonics::Factors<double> *table)
{
    if (lmax > unscaled_limit<double>())
    {
        for (int j = 0; j < block_width; ++j)
        {
            const double p[3] = {u[0][j], u[1][j], u[2][j]};
            scaled_values<true>(lmax, p, table, stride, out + j);
        }
        return;
    }
    double re[block_width] = {};
    double im[block_width] = {};
    double cur[block_width] = {};
    double prev[block_width] = {};
    for (int j = 0; j < block_width; ++j)
    {
        re[j] = 1;
    }
    double diag = y00;
    for (int m = 0; m <= lmax; ++m)
    {
        if (m > 0)
        {
            diag *= table[m * (m + 1) / 2 + m].a;
            for (int j = 0; j < block_width; ++j)
            {
                const double next = u[0][j] * re[j] - u[1][j] * im[j];
                im[j] = u[1][j] * re[j] + u[0][j] * im[j];
                re[j] = next;
            }
        }
        for (int j = 0; j < block_width; ++j)
        {
            prev[j] = 0;
            cur[j] = diag;
        }
        for (int l = m; l <= lmax; ++l)
        {
            const harmonics::Factors<double> c = table[l * (l + 1) / 2 + m];
            const std::size_t offset = (l * l + (m == 0 ? 0 : 2 * m - 1)) * stride;
            if (l > m)
            {
                for (int j = 0; j < block_width; ++j)
                {
                    const double next = c.a * u[2][j] * cur[j] - c.b * prev[j];
                    prev[j] = cur[j];
                    cur[j] = next;
                }
            }
            for (int j = 0; j < block_width; ++j)
            {
                out[offset + j] = static_cast<Output>(cur[j] * re[j]);
            }
            if (m > 0)
            {
                for (int j = 0; j < block_width; ++j)
                {
                    out[offset + stride + j] = static_cast<Output>(cur[j] * im[j]);
                }
            }
        }
    }
}

//! Apply the sparse lowering matrix to contiguous blocks of angular values.
template <int Axis, typename Real>
void block_grad(
    int limit,
    std::size_t n,
    const double u[3][block_width],
    const double *inv,
    const double *v,
    const Lower<double> *table,
    Real *out)
{
    const std::size_t pitch = n * (limit + 1) * (limit + 1);
    for (int d = 0; d < 3; ++d)
    {
        if (Axis != 3 && Axis != d)
        {
            continue;
        }
        Real *g = out + (Axis == 3 ? d * pitch : 0);
        for (int j = 0; j < block_width; ++j)
        {
            g[j] = Real(0);
        }
        for (int l = 1; l <= limit; ++l)
        {
            const std::size_t prev = l - 1;
            const double *p = v + prev * prev * block_width;
            for (int i = 0; i <= 2 * l; ++i)
            {
                const LowerRow<double> row = lower_row(l, i, d, table);
                const double *hi = p + row.first * block_width;
                const double *lo = p + row.second * block_width;
                const std::size_t lm = std::size_t(l) * l + i;
                for (int j = 0; j < block_width; ++j)
                {
                    const double dr = row.a * hi[j] + row.b * lo[j];
                    g[lm * n + j] = static_cast<Real>((dr - l * u[d][j] * v[lm * block_width + j]) * inv[j]);
                }
            }
        }
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
