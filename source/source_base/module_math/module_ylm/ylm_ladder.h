#ifndef MODULE_BASE_YLM_LADDER_H
#define MODULE_BASE_YLM_LADDER_H

#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cmath>

namespace ModuleBase
{
namespace harmonics
{
//! Fixed-width window of complex channels for the Cartesian ladder operators.
template <typename Real>
struct ComplexPair
{
    Real re;
    Real im;
};

//! Evaluate the complex columns m-Order,...,m+Order, sharing the diagonal powers.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void neighbors(
        int l,
        int m,
        const Real *q,
        Real r2,
        ComplexPair<Real> (*f)[5])
{
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    const Factors<Real> *columns = nullptr;
#else
    const Factors<Real> *columns = column_factors<Real, Order>(l, m);
#endif
    ComplexPair<Real> diag{Real(y00), 0};
    const int last = m + Order < l ? m + Order : l;
    for (int k = 0; k <= last; ++k)
    {
        if (k > 0)
        {
            // The complex diagonal omits the real basis factor sqrt(2).
            const Real a = k == 1 ? Real(-1.224744871391589) : (columns ? columns[k].a : factors<Real>(k, k).a);
            const Real next = a * (q[0] * diag.re - q[1] * diag.im);
            diag.im = a * (q[1] * diag.re + q[0] * diag.im);
            diag.re = next;
        }
        if (k < m - Order)
        {
            continue;
        }
        Real cur = 1;
        Real prev = 0;
        const int end = l - (k > m ? k - m : m - k);
        for (int n = k; n <= end; ++n)
        {
            if (n > k)
            {
                const Factors<Real> c = columns ? columns[(k - m + Order + 1) * (l + 1) + n] : factors<Real>(n, k);
                const Real next = c.a * q[2] * cur - c.b * r2 * prev;
                prev = cur;
                cur = next;
            }
            if (n >= l - Order)
            {
                const Real re = diag.re * cur;
                const Real im = diag.im * cur;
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

//! Evaluate the complex window directly to avoid a separately overflowing column.
template <int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void wide_neighbors(
        int l,
        int m,
        const Scaled *p,
        Scaled r2,
        ComplexPair<Scaled> (*window)[5])
{
    Scaled re = scaled(y00);
    Scaled im = {};
    for (int k = 0; k <= m + Order && k <= l; ++k)
    {
        if (k > 0)
        {
            const double a = k == 1 ? -1.224744871391589 : factors<double>(k, k).a;
            advance_diag(re, im, p, a);
        }
        if (k < m - Order)
        {
            continue;
        }
        const int end = l - (k > m ? k - m : m - k);
        ComplexPair<Scaled> cur = {re, im};
        ComplexPair<Scaled> prev = {};
        for (int n = k; n <= end; ++n)
        {
            if (n > k)
            {
                const Factors<double> c = factors<double>(n, k);
                const ComplexPair<Scaled> next = {
                    advance_col(c, p[2], r2, cur.re, prev.re), advance_col(c, p[2], r2, cur.im, prev.im)};
                prev = cur;
                cur = next;
            }
            if (n >= l - Order)
            {
                window[l - n][2 + k - m] = cur;
                if (k > 0 && m + k <= Order)
                {
                    const double sign = k % 2 == 0 ? 1 : -1;
                    window[l - n][2 - k - m] = {sign * cur.re, -sign * cur.im};
                }
            }
        }
    }
}

//! Apply the Cartesian ladder operators to the last three complex shells.
template <typename Real, int Order, typename Number>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void ladder_deriv(
        int l,
        int m,
        bool sine,
        const ComplexPair<Number> (*f)[5],
        Number *out)
{
    using std::sqrt;
    const Real scale = m == 0 ? Real(1) : Real(1.4142135623730951);
    out[0] = scale * (sine ? f[0][2].im : f[0][2].re);
    if (Order == 0 || l == 0)
    {
        return;
    }

    const Real p = l + m;
    const Real n = l - m;
    const Real t = Real(2 * l + 1) / Real(2 * l - 1);
    const Real a = Real(0.5) * scale * sqrt(t * n * (n - 1));
    const Real b = Real(0.5) * scale * sqrt(t * p * (p - 1));
    const Real c = scale * sqrt(t * n * p);
    out[1] = (sine ? a * f[1][3].im - b * f[1][1].im : a * f[1][3].re - b * f[1][1].re);
    out[2] = (sine ? -a * f[1][3].re - b * f[1][1].re : a * f[1][3].im + b * f[1][1].im);
    out[3] = c * (sine ? f[1][2].im : f[1][2].re);
    if (Order == 1 || l == 1)
    {
        return;
    }
    const Real s = Real(2 * l - 1) / Real(2 * l - 3);
    const Real aa = Real(0.5) * a * sqrt(s * (n - 2) * (n - 3));
    const Real bb = Real(0.5) * b * sqrt(s * (p - 2) * (p - 3));
    const Real ac = Real(0.5) * c * sqrt(s * (n - 1) * (n - 2));
    const Real bc = Real(0.5) * c * sqrt(s * (p - 1) * (p - 2));
    const Real cc = n == 0 ? Real(0) : c * sqrt(s * (n - 1) * (p - 1));
    const ComplexPair<Number> *h = f[2];
    out[9] = cc * (sine ? h[2].im : h[2].re);
    out[4] = (sine ? aa * h[4].im + bb * h[0].im : aa * h[4].re + bb * h[0].re) - Real(0.5) * out[9];
    out[5] = (sine ? -aa * h[4].re + bb * h[0].re : aa * h[4].im - bb * h[0].im);
    out[6] = (sine ? ac * h[3].im - bc * h[1].im : ac * h[3].re - bc * h[1].re);
    out[7] = -out[4] - out[9];
    out[8] = (sine ? -ac * h[3].re - bc * h[1].re : ac * h[3].im + bc * h[1].im);
}
} // namespace harmonics
} // namespace ModuleBase
#endif
