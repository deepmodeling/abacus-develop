#ifndef MODULE_BASE_YLM_RECURRENCE_H
#define MODULE_BASE_YLM_RECURRENCE_H

#include "source_base/module_math/module_ylm/generated/ylm_unit_values.h"
#include "source_base/module_math/module_ylm/generated/ylm_values.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
//! Extend a contiguous set of shells. The subdiagonal never reads an absent l-2 channel.
template <typename Real, bool Angular>
void extend(
    int first,
    int limit,
    Real x,
    Real y,
    Real z,
    const Factors<Real> *table,
    Real *v)
{
    const Real r2 = Angular ? Real(1) : x * x + y * y + z * z;
    for (int l = first; l <= limit; ++l)
    {
        const int base = l * l;
        const int prev = (l - 1) * (l - 1);
        const int older = (l - 2) * (l - 2);
        const Factors<Real> *c = table + l * (l + 1) / 2;
        v[base] = c[0].a * z * v[prev] - c[0].b * r2 * v[older];
        for (int m = 1; m < l - 1; ++m)
        {
            const Real a = c[m].a * z;
            const Real b = c[m].b * r2;
            const int i = 2 * m - 1;
            v[base + i] = a * v[prev + i] - b * v[older + i];
            v[base + i + 1] = a * v[prev + i + 1] - b * v[older + i + 1];
        }
        const Real sub = c[l - 1].a * z;
        const Real re = v[base - 2];
        const Real im = v[base - 1];
        v[base + 2 * l - 3] = sub * re;
        v[base + 2 * l - 2] = sub * im;
        v[base + 2 * l - 1] = c[l].a * (x * re - y * im);
        v[base + 2 * l] = c[l].a * (y * re + x * im);
    }
}

template <typename Real, bool Angular>
void shells(int limit, const Real *q, Real *v)
{
    low_values<Real, Angular, -1>(limit, q[0], q[1], q[2], 1, v);
    if (limit > low_lmax)
    {
        extend<Real, Angular>(low_lmax + 1, limit, q[0], q[1], q[2], host_factors<Real>(limit), v);
    }
}

//! Angular batches share the radial recurrence between +m and -m.
template <typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void batch_high(
        int limit,
        const double *u,
        const Factors<double> *table,
        std::size_t stride,
        Output *out)
{
    double re = 1;
    double im = 0;
    double diag = y00;
    for (int m = 0; m <= limit; ++m)
    {
        if (m > 0)
        {
            const double next = u[0] * re - u[1] * im;
            im = u[1] * re + u[0] * im;
            re = next;
            diag *= table ? table[m * (m + 1) / 2 + m].a : factors<double>(m, m).a;
        }
        double prev = 0;
        double cur = diag;
        for (int l = m; l <= limit; ++l)
        {
            if (l > m)
            {
                const Factors<double> c = table ? table[l * (l + 1) / 2 + m] : factors<double>(l, m);
                const double next = c.a * u[2] * cur - c.b * prev;
                prev = cur;
                cur = next;
            }
            const std::size_t j = (l * l + (m == 0 ? 0 : 2 * m - 1)) * stride;
            out[j] = static_cast<Output>(cur * re);
            if (m > 0)
            {
                out[j + stride] = static_cast<Output>(cur * im);
            }
        }
    }
}

template <int L, typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void values(
        int limit,
        const double *q,
        const Factors<double> *table,
        std::size_t stride,
        Output *out)
{
    double u[3] = {};
    batch_direction(q, u);
    // With float output, low-degree terms lost below the double exponent
    // range remain below the float rounding threshold after normalization.
    constexpr bool check_range = L < 0 || (L > 1 && sizeof(Output) == sizeof(double));
    const int degree = L < 0 ? limit : L;
    if (check_range && wide_direction<0>(degree, q, u))
    {
        return wide_batch(limit, q, table, stride, out);
    }
    if (L == 2)
    {
        low_values<double, true, 2>(limit, u[0], u[1], u[2], stride, out);
    }
    else if (L >= 0)
    {
        angular_batch<L>(limit, u[0], u[1], u[2], stride, out);
    }
    else
    {
        batch_high(limit, u, table, stride, out);
    }
}
//! SIAB passes the requested degree at runtime.
template <typename Output>
void batch_point(
    int limit,
    const double *q,
    const Factors<double> *table,
    std::size_t stride,
    Output *out)
{
    if (limit > low_lmax)
    {
        return values<-1>(limit, q, table, stride, out);
    }
    double u[3] = {};
    batch_direction(q, u);
    if (wide_direction<0>(limit, q, u))
    {
        return wide_batch(limit, q, table, stride, out);
    }
    angular_batch<-1>(limit, u[0], u[1], u[2], stride, out);
}
} // namespace harmonics
} // namespace ModuleBase
#endif
