#include "source_base/module_math/module_ylm/kernels/ylm_op.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_block.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_derivative.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace ModuleBase
{
namespace
{
// Recover only the nearly radial component. The two tangential entries
// are well conditioned and can be evaluated with ordinary lowering.
template <int Axis, typename Real>
void polar_gradient(
    int limit,
    int pole,
    const double *v,
    const double *u,
    double inv,
    std::size_t stride,
    std::size_t block,
    Real *out)
{
    const int a = (pole + 1) % 3;
    const int b = (pole + 2) % 3;
    const harmonics::Lower<double> *table = harmonics::lowering<double>(limit);
    Real *dest = out + (Axis == 3 ? pole * block : 0);
    for (int l = 1; l <= limit; ++l)
    {
        const double *prev = v + (l - 1) * (l - 1);
        for (int i = 0; i <= 2 * l; ++i)
        {
            const int lm = l * l + i;
            const double ga = harmonics::lower(l, i, a, table, prev) - l * u[a] * v[lm];
            const double gb = harmonics::lower(l, i, b, table, prev) - l * u[b] * v[lm];
            dest[lm * stride] = static_cast<Real>(-(u[a] * ga + u[b] * gb) / u[pole] * inv);
        }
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
    if (!zero && (exponent != 0 || harmonics::wide_direction<1>(lmax, q, u)))
    {
        return harmonics::scaled_shells<1, true, false>(
            lmax, q,
            [=](int lm, const harmonics::Scaled *f)
            {
                const std::size_t pos = std::size_t(lm) * ng + ig;
                if (Save)
                {
                    out[pos] = static_cast<Real>(harmonics::value(f[0]));
                }
                for (int i = 0; i < 3; ++i)
                {
                    if (Axis == 3 || Axis == i)
                    {
                        grad[pos + (Axis == 3 ? i * block : 0)] = static_cast<Real>(harmonics::value(f[1 + i]));
                    }
                }
            });
    }
    harmonics::shells<double, true>(lmax, u, v);
    if (Save)
    {
        for (std::size_t lm = 0; lm < count; ++lm)
        {
            out[lm * ng + ig] = static_cast<Real>(v[lm]);
        }
    }
    harmonics::gradients<Axis, true>(lmax, v, u, inv, ng, block, lower, grad + ig);
    const int pole = harmonics::polar_axis(u);
    if (!zero && pole >= 0 && (Axis == pole || Axis == 3))
    {
        polar_gradient<Axis>(lmax, pole, v, u, inv, ng, block, grad + ig);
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
    // Short batches need no transposed block workspace.
    if (lmax <= harmonics::low_lmax && ng < width)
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
            unsigned wide = 0;
            for (int j = 0; j < width; ++j)
            {
                const std::size_t pos = std::size_t(ig + j) * 3;
                const double q[3] = {g[pos], g[pos + 1], g[pos + 2]};
                const double sum = std::fabs(q[0]) + std::fabs(q[1]) + std::fabs(q[2]);
                if (sum == 0)
                {
                    u[1][j] = 1;
                    continue;
                }
                // A product above 2^-16 with r <= 2 excludes the polar caps
                // and guarantees representable direction powers through l=48.
                if (lmax > harmonics::fp64_safe_lmax || sum > 2 ||
                    std::fabs(q[0] * q[1] * q[2]) <= harmonics::product_min)
                {
                    double p[3] = {};
                    int exponent = 0;
                    inv[j] = 1.0 / harmonics::direction(q, p, &exponent);
                    if (exponent != 0 || harmonics::wide_direction<1>(lmax, q, p) || harmonics::polar_axis(p) >= 0)
                    {
                        wide |= 1u << j;
                        continue;
                    }
                }
                else
                {
                    inv[j] = 1.0 / std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
                }
                for (int d = 0; d < 3; ++d)
                {
                    u[d][j] = q[d] * inv[j];
                }
            }
            if (wide != (1u << width) - 1)
            {
                harmonics::block_values(lmax, width, u, v, table);
                if (Save)
                {
                    for (std::size_t lm = 0; lm < count; ++lm)
                    {
                        std::copy_n(v + lm * width, width, out + lm * ng + ig);
                    }
                }
                harmonics::block_grad<Axis>(lmax, ng, u, inv, v, lower, grad + ig);
            }
            if (wide)
            {
                for (int j = 0; j < width; ++j)
                {
                    if (wide & (1u << j))
                    {
                        const int point = ig + j;
                        point_grad<Axis, Save>(lmax, ng, point, g, grad, out, lower, v);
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
