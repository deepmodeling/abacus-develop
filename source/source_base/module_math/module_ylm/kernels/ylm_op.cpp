#include "source_base/module_math/module_ylm/kernels/ylm_op.h"
#include "source_base/module_math/module_ylm/ylm_block.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace ModuleBase
{
static_assert(harmonics::low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

namespace
{
template <typename Real>
void load_point(const Real *g, std::size_t i, double *q)
{
    for (int d = 0; d < 3; ++d)
    {
        q[d] = g[3 * i + d];
    }
}
void load_point(const Vector3<double> *g, std::size_t i, double *q)
{
    q[0] = g[i].x;
    q[1] = g[i].y;
    q[2] = g[i].z;
}

template <int L, typename Input, typename Output>
void batch(
    int ng,
    int lmax,
    std::size_t stride,
    const Input *g,
    Output *ylm)
{
    constexpr int width = harmonics::block_width;
    if (L == 0)
    {
        // Fixed-size fills let the compiler unroll consecutive stores of Y00.
        const int end = ng / width * width;
        for (int i = 0; i < end; i += width)
        {
            std::fill_n(ylm + i, width, static_cast<Output>(harmonics::y00));
        }
        std::fill_n(ylm + end, ng - end, static_cast<Output>(harmonics::y00));
        return;
    }
    // Starting at 25 channels, scatter stores across many rows become expensive.
    const bool blocked = L < 0 || L >= 4;
    const int end = blocked ? ng / width * width : 0;
    const harmonics::Factors<double> *table = L < 0 ? harmonics::host_factors<double>(lmax) : nullptr;
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        if (end)
        {
#ifdef _OPENMP
#pragma omp for nowait
#endif
            for (int i = 0; i < end; i += width)
            {
                double u[3][width] = {};
                unsigned wide = 0;
                for (int j = 0; j < width; ++j)
                {
                    double q[3] = {};
                    double p[3] = {};
                    const int ig = i + j;
                    load_point(g, ig, q);
                    // The squared norm of every finite float vector fits in double.
                    constexpr bool low_float = L > 0 && sizeof(Output) == sizeof(float);
                    const double sum = std::fabs(q[0]) + std::fabs(q[1]) + std::fabs(q[2]);
                    // The 1-norm is between r and sqrt(3) r.
                    const double small = 2 * std::sqrt(std::numeric_limits<double>::min());
                    const double large = 0.5 * std::sqrt(std::numeric_limits<double>::max());
                    if (low_float || (sum >= small && sum <= large))
                    {
                        const double r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
                        if (low_float && r2 == 0)
                        {
                            u[1][j] = 1;
                            continue;
                        }
                        const double inv = 1.0 / std::sqrt(r2);
                        for (int d = 0; d < 3; ++d)
                        {
                            p[d] = q[d] * inv;
                        }
                    }
                    else
                    {
                        harmonics::batch_direction(q, p);
                    }
                    if (!low_float && harmonics::wide_direction<0>(lmax, q, p))
                    {
                        wide |= 1u << j;
                        continue;
                    }
                    for (int d = 0; d < 3; ++d)
                    {
                        u[d][j] = p[d];
                    }
                }
                if (wide != (1u << width) - 1)
                {
                    if (L < 0)
                    {
                        harmonics::block_values(lmax, stride, u, ylm + i, table);
                    }
                    else
                    {
                        double v[((L + 1) * (L + 1) + 1) * width];
                        for (int j = 0; j < width; ++j)
                        {
                            harmonics::angular_batch<L>(L, u[0][j], u[1][j], u[2][j], width, v + j);
                        }
                        for (int lm = 0; lm < (L + 1) * (L + 1); ++lm)
                        {
                            for (int j = 0; j < width; ++j)
                            {
                                ylm[lm * stride + i + j] = static_cast<Output>(v[lm * width + j]);
                            }
                        }
                    }
                }
                if (wide)
                {
                    for (int j = 0; j < width; ++j)
                    {
                        if (wide & (1u << j))
                        {
                            double q[3] = {};
                            const int ig = i + j;
                            load_point(g, ig, q);
                            Output *column = ylm + ig;
                            harmonics::wide_batch(lmax, q, table, stride, column);
                        }
                    }
                }
            }
        }
        if (end < ng)
        {
#ifdef _OPENMP
#pragma omp for nowait
#endif
            for (int ig = end; ig < ng; ++ig)
            {
                double q[3] = {};
                load_point(g, ig, q);
                harmonics::values<L>(lmax, q, table, stride, ylm + ig);
            }
        }
    }
}

template <typename Input, typename Output>
void batch_values(
    int ng,
    int lmax,
    std::size_t stride,
    const Input *g,
    Output *ylm)
{
    switch (lmax)
    {
    case 0:
        batch<0>(ng, lmax, stride, g, ylm);
        break;
    case 1:
        batch<1>(ng, lmax, stride, g, ylm);
        break;
    case 2:
        batch<2>(ng, lmax, stride, g, ylm);
        break;
    case 3:
        batch<3>(ng, lmax, stride, g, ylm);
        break;
    case 4:
        batch<4>(ng, lmax, stride, g, ylm);
        break;
    case 5:
        batch<5>(ng, lmax, stride, g, ylm);
        break;
    case 6:
        batch<6>(ng, lmax, stride, g, ylm);
        break;
    default:
        batch<-1>(ng, lmax, stride, g, ylm);
        break;
    }
}
} // namespace
void eval_ylm_real_cpu_vec3(
    int ng,
    int lmax,
    std::int64_t row_stride,
    const Vector3<double> *g,
    double *ylm)
{
    batch_values(ng, lmax, row_stride, g, ylm);
}

template <typename Real, typename Device>
void cal_ylm_real_op<Real, Device>::operator()(
    const Device *,
    int ng,
    int lmax,
    const Real *g,
    Real *ylm)
{
    batch_values(ng, lmax, ng, g, ylm);
}

template struct cal_ylm_real_op<float, base_device::DEVICE_CPU>;
template struct cal_ylm_real_op<double, base_device::DEVICE_CPU>;

} // namespace ModuleBase
