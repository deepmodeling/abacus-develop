#include "source_base/module_math/module_ylm/kernels/ylm_op.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_block.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_derivative.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace ModuleBase
{
namespace
{
template <typename Real>
void rescale_point(
    int exponent,
    std::size_t rows,
    int ng,
    Real *grad)
{
    for (std::size_t k = 0; k < rows; ++k)
    {
        grad[k * ng] = std::ldexp(grad[k * ng], -exponent);
    }
}

template <int Axis, bool Save, typename Real>
void point_grad(
    int lmax,
    int ng,
    int ig,
    const Real *g,
    Real *grad,
    Real *out,
    const harmonics::Lower<double> *lower,
    double *v)
{
    const std::size_t count = std::size_t(lmax + 1) * (lmax + 1);
    const std::size_t block = count * ng;
    const std::size_t offset = 3 * std::size_t(ig);
    const double q[3] = {g[offset], g[offset + 1], g[offset + 2]};
    const bool zero = q[0] == 0 && q[1] == 0 && q[2] == 0;
    if (!Save && zero)
    {
        const std::size_t n = Axis == 3 ? 3 * count : count;
        for (std::size_t k = 0; k < n; ++k)
        {
            grad[k * ng + ig] = Real(0);
        }
        return;
    }
    double u[3] = {0, 1, 0};
    int exponent = 0;
    const double inv = zero ? 0.0 : 1.0 / harmonics::direction(q, u, &exponent);
    harmonics::shells<double, true>(lmax, u, v);
    if (Save)
    {
        for (std::size_t lm = 0; lm < count; ++lm)
        {
            out[lm * ng + ig] = static_cast<Real>(v[lm]);
        }
    }
    harmonics::gradients<Axis, true>(lmax, v, u, inv, ng, block, lower, grad + ig);
    if (exponent != 0)
    {
        rescale_point(exponent, Axis == 3 ? 3 * count : count, ng, grad + ig);
    }
}

template <int Axis, bool Save, typename Real>
void batch_grad(
    int lmax,
    int ng,
    const Real *g,
    Real *grad,
    Real *out)
{
    const std::size_t count = std::size_t(lmax + 1) * (lmax + 1);
    const std::size_t block = count * ng;
    if (lmax == 0)
    {
        if (Save)
        {
            std::fill_n(out, ng, static_cast<Real>(harmonics::y00));
        }
        const std::size_t size = Axis == 3 ? 3 * block : block;
        std::fill_n(grad, size, Real(0));
        return;
    }
    constexpr int width = harmonics::block_width;
    // For joint output, consecutive stores to all four planes pay off even in low shells.
    if (lmax <= harmonics::low_lmax && (!Save || ng < width))
    {
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int ig = 0; ig < ng; ++ig)
        {
            double values[harmonics::low_count];
            point_grad<Axis, Save>(lmax, ng, ig, g, grad, out, nullptr, values);
        }
        return;
    }
    const int end = ng / width * width;
    const harmonics::Factors<double> *table = harmonics::host_factors<double>(lmax);
    const harmonics::Lower<double> *lower = harmonics::lowering<double>(lmax);
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        // Only threads assigned a full block need a width-by-count workspace.
        std::vector<double> values;
#ifdef _OPENMP
#pragma omp for nowait
#endif
        for (int ig = 0; ig < end; ig += width)
        {
            values.resize(width * count);
            double *v = values.data();
            double u[3][width] = {};
            double inv[width] = {};
            int exponents[width] = {};
            bool scaled = false;
            for (int j = 0; j < width; ++j)
            {
                const std::size_t pos = std::size_t(ig + j) * 3;
                const double q[3] = {g[pos], g[pos + 1], g[pos + 2]};
                if (q[0] == 0 && q[1] == 0 && q[2] == 0)
                {
                    u[1][j] = 1;
                    continue;
                }
                double p[3] = {};
                inv[j] = 1.0 / harmonics::direction(q, p, &exponents[j]);
                scaled |= exponents[j] != 0;
                for (int d = 0; d < 3; ++d)
                {
                    u[d][j] = p[d];
                }
            }
            harmonics::block_values(lmax, width, u, v, table);
            if (Save)
            {
                for (std::size_t lm = 0; lm < count; ++lm)
                {
                    std::copy_n(v + lm * width, width, out + lm * ng + ig);
                }
            }
            harmonics::block_grad<Axis>(lmax, ng, u, inv, v, lower, grad + ig);
            if (scaled)
            {
                for (int j = 0; j < width; ++j)
                {
                    if (exponents[j] != 0)
                    {
                        rescale_point(exponents[j], Axis == 3 ? 3 * count : count, ng, grad + ig + j);
                    }
                }
            }
        }
#ifdef _OPENMP
#pragma omp for nowait
#endif
        for (int ig = end; ig < ng; ++ig)
        {
            values.resize(count);
            point_grad<Axis, Save>(lmax, ng, ig, g, grad, out, lower, values.data());
        }
    }
}
} // namespace

template <typename Real>
void ylm_grad_cpu(
    int lmax,
    int ng,
    const Real *g,
    Real *grad,
    int axis)
{
    switch (axis)
    {
    case 0:
        batch_grad<0, false, Real>(lmax, ng, g, grad, nullptr);
        break;
    case 1:
        batch_grad<1, false, Real>(lmax, ng, g, grad, nullptr);
        break;
    case 2:
        batch_grad<2, false, Real>(lmax, ng, g, grad, nullptr);
        break;
    case 3:
        batch_grad<3, false, Real>(lmax, ng, g, grad, nullptr);
        break;
    }
}

template <typename Real>
void ylm_value_grad(
    int lmax,
    int ng,
    const Real *g,
    Real *values,
    Real *grad)
{
    batch_grad<3, true>(lmax, ng, g, grad, values);
}
template void ylm_value_grad(
    int,
    int,
    const float *,
    float *,
    float *);
template void ylm_value_grad(
    int,
    int,
    const double *,
    double *,
    double *);

template void ylm_grad_cpu(
    int,
    int,
    const float *,
    float *,
    int);
template void ylm_grad_cpu(
    int,
    int,
    const double *,
    double *,
    int);
} // namespace ModuleBase
