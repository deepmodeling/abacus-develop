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
#include "source_base/module_math/module_ylm/generated/ylm_device_a.h"
#include "source_base/module_math/module_ylm/generated/ylm_device_b.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cfloat>
#include <cmath>
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
static_assert(low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

//! Fixed-width window of complex channels for the Cartesian ladder operators.
template <typename Real>
struct Pair
{
    Real re;
    Real im;
};

//! Evaluate the complex columns m-Order,...,m+Order, sharing the diagonal powers.
template <typename Real, int Order, bool Scaled>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void neighbors(
        int l,
        int m,
        const Real *q,
        Real r2,
        int degree_exp,
        Pair<Real> (*f)[5])
{
    using std::ldexp;
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    const Factors<Real> *columns = nullptr;
#else
    const Factors<Real> *columns = column_factors<Real, Order>(l, m);
#endif
    ScaledPair<Real> xy{q[0], q[1], 0};
    if (Scaled)
    {
        balance(xy);
    }
    ScaledPair<Real> diag{Real(y00), 0, 0};
    const int last = m + Order < l ? m + Order : l;
    for (int k = 0; k <= last; ++k)
    {
        if (k > 0)
        {
            // The complex diagonal omits the real basis factor sqrt(2).
            const Real a = k == 1 ? Real(-1.224744871391589) : (columns ? columns[k].a : factors<Real>(k, k).a);
            next_diagonal<Scaled>(diag, xy, a);
        }
        if (k < m - Order)
        {
            continue;
        }
        ScaledPair<Real> col{1, 0, 0};
        const int end = l - (k > m ? k - m : m - k);
        for (int n = k; n <= end; ++n)
        {
            if (n > k)
            {
                const Factors<Real> c = columns ? columns[(k - m + Order + 1) * (l + 1) + n] : factors<Real>(n, k);
                next_column<Scaled>(col, c, q[2], r2);
            }
            if (n >= l - Order)
            {
                Real re = diag.x * col.x;
                Real im = diag.y * col.x;
                if (Scaled)
                {
                    const int e = diag.exponent + col.exponent + n * degree_exp;
                    re = ldexp(re, e);
                    im = ldexp(im, e);
                }
                f[l - n][2 + k - m] = {re, im};
                if (k > 0 && m + k <= Order)
                {
                    const Real sign = k % 2 == 0 ? Real(1) : Real(-1);
                    f[l - n][2 - k - m] = {sign * re, -sign * im};
                }
            }
        }
    }
}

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

//! Apply the Cartesian ladder operators to the last three complex shells.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void combine(
        int l,
        int m,
        bool sine,
        const Pair<Real> (*f)[5],
        Real *out)
{
    using std::sqrt;
    const Real scale = m == 0 ? Real(1) : Real(1.4142135623730951);
    out[0] = scale * (sine ? f[0][2].im : f[0][2].re);
    if (Order == 0)
    {
        return;
    }

    const Real p = l + m;
    const Real n = l - m;
    const Real t = Real(2 * l + 1) / Real(2 * l - 1);
    const Real a = scale * sqrt(t * n * (n - 1));
    const Real b = scale * sqrt(t * p * (p - 1));
    const Real c = scale * sqrt(t * n * p);
    out[1] = Real(0.5) * (sine ? a * f[1][3].im - b * f[1][1].im : a * f[1][3].re - b * f[1][1].re);
    out[2] = Real(0.5) * (sine ? -a * f[1][3].re - b * f[1][1].re : a * f[1][3].im + b * f[1][1].im);
    out[3] = c * (sine ? f[1][2].im : f[1][2].re);
    if (Order == 1)
    {
        return;
    }
    const Real s = Real(2 * l - 1) / Real(2 * l - 3);
    const Real aa = a * sqrt(s * (n - 2) * (n - 3));
    const Real bb = b * sqrt(s * (p - 2) * (p - 3));
    const Real ac = c * sqrt(s * (n - 1) * (n - 2));
    const Real bc = c * sqrt(s * (p - 1) * (p - 2));
    const Real cc = n == 0 ? Real(0) : c * sqrt(s * (n - 1) * (p - 1));
    const Pair<Real> *h = f[2];
    out[9] = cc * (sine ? h[2].im : h[2].re);
    out[4] = Real(0.25) * (sine ? aa * h[4].im + bb * h[0].im : aa * h[4].re + bb * h[0].re) - Real(0.5) * out[9];
    out[5] = Real(0.25) * (sine ? -aa * h[4].re + bb * h[0].re : aa * h[4].im - bb * h[0].im);
    out[6] = Real(0.5) * (sine ? ac * h[3].im - bc * h[1].im : ac * h[3].re - bc * h[1].re);
    out[7] = -out[4] - out[9];
    out[8] = Real(0.5) * (sine ? -ac * h[3].re - bc * h[1].re : ac * h[3].im + bc * h[1].im);
}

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
    Pair<Real> f[Order + 1][5] = {};
    neighbors<Real, Order, false>(l, m, q, r2, 0, f);
    combine<Real, Order>(l, m, sine, f, out);
}

//! Combine neighboring shells after restoring the exponent for each degree.
template <typename Real, int Order, bool Angular>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void scaled_channel(
        int l,
        int lm,
        const Real *q,
        Real radius,
        Real *out)
{
    double p[3] = {};
    const int e = scaled_point<Angular>(q, p);
    const double r2 = Angular ? 1 : p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    double f[width<Order>()] = {};
    const int index = lm - l * l;
    const int m = (index + 1) / 2;
    const bool sine = index > 0 && index % 2 == 0;
    Pair<double> window[Order + 1][5] = {};
    neighbors<double, Order, true>(l, m, p, r2, e, window);
    combine<double, Order>(l, m, sine, window, f);
    if (Angular)
    {
        angular<double, Order>(l, p, radius, f);
    }
    for (int i = 0; i < width<Order>(); ++i)
    {
        out[i] = static_cast<Real>(f[i]);
    }
}

//! The diagonal contains (x + i y)^m. A tiny diagonal can vanish before the column grows.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    bool scale_diagonal(int l, int lm, const Real *q)
{
    using std::fabs;
    using std::frexp;
    const Real x = fabs(q[0]);
    const Real y = fabs(q[1]);
    const Real xy = x > y ? x : y;
    const int m = (lm - l * l + 1) / 2;
    const int last = m + Order < l ? m + Order : l;
    int exponent = 0;
    frexp(xy, &exponent);
    // For xy > 0, xy >= 2^(exponent-1). At the pole frexp returns exponent 0.
    constexpr int min_exp = sizeof(Real) == sizeof(float) ? FLT_MIN_EXP : DBL_MIN_EXP;
    return last * (exponent - 1) <= min_exp + 1;
}

//! q is a unit direction for angular derivatives and a Cartesian point otherwise.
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
        if (l > unscaled_limit<Real>() || scale_diagonal<Real, Order>(l, lm, q))
        {
            return scaled_channel<Real, Order, Angular>(l, lm, q, radius, out);
        }
        const Real r2 = Angular ? Real(1) : q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
        if (sizeof(Real) == sizeof(float) && l <= device_lmax)
        {
            device_column<Order>(l, lm, q, r2, out);
            break;
        }
#endif
        high_channel<Real, Order>(l, lm, q, r2, out);
    }
    if (Angular)
    {
        angular<Real, Order>(l, q, radius, out);
    }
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
    // In float the direction error is amplified by l^2 in the angular Hessian.
    if (Angular && sizeof(Real) == sizeof(float) && l > low_lmax && (Order == 2 || l > unscaled_limit<Real>()))
    {
        const double x = point[0];
        const double y = point[1];
        const double z = point[2];
        const double r = sqrt(x * x + y * y + z * z);
        const double u[3] = {x / r, y / r, z / r};
        double f[width<Order>()] = {};
        if (l > unscaled_limit<Real>())
        {
            scaled_channel<double, Order, true>(l, lm, u, r, f);
        }
        else
        {
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
            device_column<Order>(l, lm, u, 1.0, f);
            angular<double, Order>(l, u, r, f);
#else
            at_point<double, Order, true>(l, lm, u, r, f);
#endif
        }
        for (int i = 0; i < width<Order>(); ++i)
        {
            out[i] = static_cast<Real>(f[i]);
        }
        return;
    }
    Real u[3] = {};
    int exponent = 0;
    const Real radius = Angular ? direction(point, u, &exponent) : Real(1);
    const Real *q = Angular ? u : point;
    at_point<Real, Order, Angular>(l, lm, q, radius, out);
    if (Angular && Order > 0 && exponent != 0)
    {
        rescale_derivatives<Real, Order>(exponent, 1, out + 1, out + 4);
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
