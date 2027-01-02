#ifndef MODULE_BASE_YLM_CHANNEL_H
#define MODULE_BASE_YLM_CHANNEL_H

#include "source_base/module_math/module_ylm/generated/ylm_channel_l0.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l1.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l2.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l3.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l4.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l5.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l6a.h"
#include "source_base/module_math/module_ylm/generated/ylm_channel_l6b.h"
#include "source_base/module_math/module_ylm/generated/ylm_reduced.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_ladder.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cfloat>
#include <cmath>

#if defined(__CUDACC__) || defined(__HIPCC__)
#include "source_base/module_math/module_ylm/generated/ylm_device_a.h"
#include "source_base/module_math/module_ylm/generated/ylm_device_b.h"
#endif

namespace ModuleBase
{
namespace harmonics
{
static_assert(low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
//! Evaluate W_m(x,y) P_lm(z,s), s=r^2. The first two s derivatives supply
//! the m+1 and m+2 terms. Axial derivatives use the l-1 and l-2 coefficients.
template <int Order, typename Real>
__device__ void device_column(
    int l,
    int lm,
    const Real *q,
    Real r2,
    Real *out)
{
    using std::sqrt;
    const int index = lm - l * l;
    const int m = (index + 1) / 2;
    const bool sine = index > 0 && index % 2 == 0;
    const Real x = q[0];
    const Real y = q[1];
    const Real z = q[2];
    Real re = 1;
    Real im = 0;
    Real dx = 0;
    Real dy = 0;
    Real dxx = 0;
    Real dxy = 0;
    for (int k = 0; k < m; ++k)
    {
        dxx = dx;
        dxy = dy;
        dx = sine ? im : re;
        dy = sine ? re : -im;
        const Real next = x * re - y * im;
        im = y * re + x * im;
        re = next;
    }
    const Real w = sine ? im : re;
    dx *= m;
    dy *= m;
    dxx *= m * (m - 1);
    dxy *= m * (m - 1);
    Real p = device_diag[m];
    Real prev = 0;
    Real older = 0;
    Real ds = 0;
    Real ds_prev = 0;
    Real dss = 0;
    Real dss_prev = 0;
    // Column m contains the entries n=m+1,...,device_lmax.
    const int offset = m * (2 * device_lmax + 1 - m) / 2;
#pragma unroll 4
    for (int j = 0; j < l - m; ++j)
    {
        const Real a = column_a[offset + j] * z;
        const Real b = column_b[offset + j];
        const Real next = a * p - b * r2 * prev;
        const Real ds_next = a * ds - b * (r2 * ds_prev + prev);
        const Real dss_next = a * dss - b * (r2 * dss_prev + 2 * ds_prev);
        older = prev;
        prev = p;
        p = next;
        ds_prev = ds;
        ds = ds_next;
        dss_prev = dss;
        dss = dss_next;
    }
    out[0] = w * p;
    if (Order == 0)
    {
        return;
    }
    const Real c = sqrt(Real((2 * l + 1) * (l - m) * (l + m)) / (2 * l - 1));
    out[1] = dx * p + 2 * x * w * ds;
    out[2] = dy * p + 2 * y * w * ds;
    out[3] = c * w * prev;
    if (Order == 1)
    {
        return;
    }
    const Real cc = sqrt(Real(2 * l + 1) * (l - m) * (l + m) * (l - m - 1) * (l + m - 1) / (2 * l - 3));
    out[4] = dxx * p + (4 * x * dx + 2 * w) * ds + 4 * x * x * w * dss;
    out[5] = dxy * p + 2 * (x * dy + y * dx) * ds + 4 * x * y * w * dss;
    out[6] = c * (dx * prev + 2 * x * w * ds_prev);
    out[7] = -dxx * p + (4 * y * dy + 2 * w) * ds + 4 * y * y * w * dss;
    out[8] = c * (dy * prev + 2 * y * w * ds_prev);
    out[9] = cc * w * older;
}
#endif

//! In the complex basis, dx +/- i dy changes m by +/- 1 and dz preserves m.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void high_channel(
        int l,
        int lm,
        const Real *q,
        Real r2,
        Real *out)
{
    using std::sqrt;
    const int i = lm - l * l;
    const int m = (i + 1) / 2;
    const bool sine = m > 0 && i % 2 == 0;
    if (Order == 0)
    {
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
        const Factors<Real> *columns = nullptr;
#else
        const Factors<Real> *columns = column_factors<Real, 0>(l, m);
#endif
        Real x = Real(y00);
        Real y = 0;
        for (int k = 1; k <= m; ++k)
        {
            const Real a = columns ? columns[k].a : factors<Real>(k, k).a;
            const Real re = a * (q[0] * x - q[1] * y);
            y = a * (q[1] * x + q[0] * y);
            x = re;
        }
        Real prev = 0;
        Real cur = sine ? y : x;
        for (int n = m + 1; n <= l; ++n)
        {
            const Factors<Real> c = columns ? columns[l + 1 + n] : factors<Real>(n, m);
            const Real next = c.a * q[2] * cur - c.b * r2 * prev;
            prev = cur;
            cur = next;
        }
        out[0] = cur;
        return;
    }
#if !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)
    if (Order == 1 && m == 0)
    {
        // For a zonal harmonic the two transverse components share dP/d(r^2).
        const Factors<Real> *column = column_factors<Real, 0>(l, 0) + l + 1;
        Real p = Real(y00);
        Real prev = 0;
        Real ds = 0;
        Real ds_prev = 0;
        for (int n = 1; n <= l; ++n)
        {
            const Real a = column[n].a * q[2];
            const Real b = column[n].b;
            const Real next = a * p - b * r2 * prev;
            const Real slope = a * ds - b * (prev + r2 * ds_prev);
            prev = p;
            p = next;
            ds_prev = ds;
            ds = slope;
        }
        out[0] = p;
        out[1] = 2 * q[0] * ds;
        out[2] = 2 * q[1] * ds;
        out[3] = l * sqrt(Real(2 * l + 1) / Real(2 * l - 1)) * prev;
        return;
    }
#endif
    ComplexPair<Real> f[Order + 1][5] = {};
    neighbors<Real, Order>(l, m, q, r2, f);
    ladder_deriv<Real, Order>(l, m, sine, f, out);
}

//! Carry complete neighboring harmonics through the column and the lowering step.
//! For raw angular inputs, normalize in scaled arithmetic and recompute the radius.
template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__ __noinline__
#endif
    void scaled_channel(
        int l,
        int lm,
        const Real *q,
        Real radius,
        bool normalize,
        Real *out)
{
    Scaled p[3] = {scaled(q[0]), scaled(q[1]), scaled(q[2])};
    const Scaled r = Angular && normalize ? scaled_direction(p) : scaled(radius);
    const Scaled r2 = Angular ? scaled(1) : squared_norm(p);
    const int index = lm - l * l;
    const int m = (index + 1) / 2;
    ComplexPair<Scaled> window[Order + 1][5] = {};
    wide_neighbors<Order>(l, m, p, r2, window);
    Scaled f[width<Order>()] = {};
    const bool sine = index > 0 && index % 2 == 0;
    ladder_deriv<double, Order>(l, m, sine, window, f);
    if (Angular)
    {
        const int axis = Order == 0 ? -1 : scaled_axis(p);
        scaled_angular<Order>(l, p, r, axis, f);
    }
    else if (Order > 0 && sizeof(Real) == sizeof(double))
    {
        // Low-degree float solids already use the direct Cartesian polynomials.
        reduced_derivs<Order, false>(lm, p, f);
    }
    for (int i = 0; i < width<Order>(); ++i)
    {
        out[i] = static_cast<Real>(value(f[i]));
    }
}

//! Angular inputs supply the unit direction and inverse radius. Solid inputs use the original point.
template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void regular_channel(
        int l,
        int lm,
        const Real *q,
        Real inv,
        Real *out)
{
    switch (l)
    {
    case 0:
        return channel_0<Real, Order>(lm, q, out);
    case 1:
        channel_1<Real, Order>(lm, q, out);
        break;
    case 2:
        channel_2<Real, Order>(lm, q, out);
        break;
    case 3:
        channel_3<Real, Order>(lm, q, out);
        break;
    case 4:
        channel_4<Real, Order>(lm, q, out);
        break;
    case 5:
        channel_5<Real, Order>(lm, q, out);
        break;
    case 6:
        if (lm < channel_split)
        {
            channel_6a<Real, Order>(lm, q, out);
        }
        else
        {
            channel_6b<Real, Order>(lm, q, out);
        }
        break;
    default:
        const Real r2 = Angular ? Real(1) : q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
        if (sizeof(Real) == sizeof(float))
        {
            device_column<Order>(l, lm, q, r2, out);
            break;
        }
#endif
        high_channel<Real, Order>(l, lm, q, r2, out);
    }
    if (Angular && Order == 1)
    {
        if (regular_unit(l, q))
        {
            const Real radial = l * out[0];
            for (int d = 0; d < 3; ++d)
            {
                out[1 + d] = (out[1 + d] - q[d] * radial) * inv;
            }
            return;
        }
        return tangent_grad(q, inv, out);
    }
    if (Angular && Order == 2)
    {
        const int axis = polar_axis(q);
        project<Real, Order>(l, q, axis, out);
        scale_angular<Order>(inv, out);
    }
}

//! Homogeneity restores a separate exponent for each derivative order.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void shifted_channel(
        int l,
        int lm,
        const Real *q,
        int shift,
        Real *out)
{
    const Real p[3] = {std::ldexp(q[0], -shift), std::ldexp(q[1], -shift), std::ldexp(q[2], -shift)};
    const Real r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    device_column<Order>(l, lm, p, r2, out);
#else
    high_channel<Real, Order>(l, lm, p, r2, out);
#endif
    for (int i = 0; i < width<Order>(); ++i)
    {
        const int degree = l - (i == 0 ? 0 : i < 4 ? 1 : 2);
        const int exponent = shift * degree;
        out[i] = std::ldexp(out[i], exponent);
    }
}

//! All degree-six products of finite float coordinates fit in double, including subnormals.
//! Evaluate the polynomial directly to avoid cancellation between larger neighboring harmonics.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__ __noinline__
#endif
    void low_solid_wide(
        int l,
        int lm,
        const Real *q,
        Real *out)
{
    const double point[3] = {q[0], q[1], q[2]};
    double result[width<Order>()] = {};
    regular_channel<double, Order, false>(l, lm, point, 1.0, result);
    for (int i = 0; i < width<Order>(); ++i)
    {
        out[i] = static_cast<Real>(result[i]);
    }
}

//! Check the dynamic range before selecting a single-channel recurrence.
template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void column_at_point(
        int l,
        int lm,
        const Real *q,
        Real radius,
        Real *out)
{
    constexpr bool normalize = false;
    if (Angular && Order > 0 && radius < (sizeof(Real) == sizeof(float) ? FLT_MIN : DBL_MIN))
    {
        return scaled_channel<Real, Order, Angular>(l, lm, q, radius, normalize, out);
    }
    if (l > low_lmax && sizeof(Real) == sizeof(float))
    {
        if (l > device_lmax)
        {
            return scaled_channel<Real, Order, Angular>(l, lm, q, radius, normalize, out);
        }
        // A common binary shift must retain every factor in the neighboring columns.
        const Real x = std::fabs(q[0]);
        const Real y = std::fabs(q[1]);
        const Real z = std::fabs(q[2]);
        const Real big = x > y ? x : y;
        const Real small = x > y ? y : x;
        int shift = 0;
        const Real largest = big > z ? big : z;
        if (!Angular && (largest > 1 || largest < Real(0.5)))
        {
            std::frexp(largest, &shift);
        }
        const int m = (lm - l * l + 1) / 2;
        if (wide_column(l, m, big, small, z, shift, Angular))
        {
            return scaled_channel<Real, Order, Angular>(l, lm, q, radius, normalize, out);
        }
        if (!Angular && shift != 0)
        {
            return shifted_channel<Real, Order>(l, lm, q, shift, out);
        }
    }
    else if (l > 1 || (Angular && Order > 0 && l > 0))
    {
        if (!(Angular && regular_unit(l, q)) && wide_range<Angular>(l, q))
        {
            return scaled_channel<Real, Order, Angular>(l, lm, q, radius, normalize, out);
        }
    }
    const Real inv = Angular && Order > 0 ? Real(1) / radius : Real(1);
    regular_channel<Real, Order, Angular>(l, lm, q, inv, out);
}

//! Keep the low-degree float polynomials independent of column rescaling.
template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void at_point(
        int l,
        int lm,
        const Real *q,
        Real radius,
        Real *out)
{
    if (!Angular && sizeof(Real) == sizeof(float) && l <= low_lmax)
    {
        constexpr Real lo = fp32_solid_min;
        const Real x = std::fabs(q[0]);
        const Real y = std::fabs(q[1]);
        const Real z = std::fabs(q[2]);
        const bool large = x > fp32_coord_max || y > fp32_coord_max || z > fp32_coord_max;
        const bool small = (x != 0 && x < lo) || (y != 0 && y < lo) || (z != 0 && z < lo);
        if (large || small)
        {
            return low_solid_wide<Real, Order>(l, lm, q, out);
        }
        return regular_channel<Real, Order, false>(l, lm, q, Real(1), out);
    }
    column_at_point<Real, Order, Angular>(l, lm, q, radius, out);
}

template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void channel(
        int l,
        int lm,
        const Real *point,
        Real *out)
{
    if (l == 0)
    {
        return channel_0<Real, Order>(lm, point, out);
    }
    if (!Angular && l == 1)
    {
        return channel_1<Real, Order>(lm, point, out);
    }
    if (sizeof(Real) == sizeof(double) && regular_point(l, point[0], point[1], point[2]))
    {
        if (!Angular)
        {
            return regular_channel<Real, Order, false>(l, lm, point, Real(1), out);
        }
        const Real norm = sqrt(point[0] * point[0] + point[1] * point[1] + point[2] * point[2]);
        const Real inv = Real(1) / norm;
        const Real unit[3] = {point[0] * inv, point[1] * inv, point[2] * inv};
        return regular_channel<Real, Order, true>(l, lm, unit, inv, out);
    }
    // In float the direction error is amplified by l^2 in the angular Hessian.
    if (Angular && sizeof(Real) == sizeof(float) && l > low_lmax && (Order == 2 || l > device_lmax))
    {
        const double x = point[0];
        const double y = point[1];
        const double z = point[2];
        const double r = sqrt(x * x + y * y + z * z);
        const double u[3] = {x / r, y / r, z / r};
        double f[width<Order>()] = {};
        at_point<double, Order, true>(l, lm, u, r, f);
        for (int i = 0; i < width<Order>(); ++i)
        {
            out[i] = static_cast<Real>(f[i]);
        }
        return;
    }
    Real u[3] = {};
    int exponent = 0;
    const Real radius = Angular ? direction(point, u, &exponent) : Real(1);
    // Recover direction cosines lost during normalization from the original coordinates.
    const bool normalize = Angular && (exponent != 0 || (u[0] == 0 && point[0] != 0) || (u[1] == 0 && point[1] != 0) ||
                                          (u[2] == 0 && point[2] != 0));
    if (normalize)
    {
        return scaled_channel<Real, Order, true>(l, lm, point, radius, normalize, out);
    }
    const Real *q = Angular ? u : point;
    at_point<Real, Order, Angular>(l, lm, q, radius, out);
}
} // namespace harmonics
} // namespace ModuleBase
#endif
