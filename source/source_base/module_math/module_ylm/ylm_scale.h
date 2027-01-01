#ifndef MODULE_BASE_YLM_SCALE_H
#define MODULE_BASE_YLM_SCALE_H

#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include <cfloat>
#include <cmath>
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
//! Allow up to two exponent bits per degree for the separated column polynomial.
//! At the pole its magnitude relative to the diagonal is bounded by
//! sqrt((2l+1)/(2m+1) * binomial(l+m,2m)).
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    constexpr int unscaled_limit()
{
    return (sizeof(Real) == sizeof(float) ? FLT_MAX_EXP : DBL_MAX_EXP) / 2;
}

//! Two mantissas sharing a power of two, for a complex diagonal or successive column terms.
template <typename Real>
struct ScaledPair
{
    Real x;
    Real y;
    int exponent;
};

//! Keep enough headroom for multiplying a diagonal by a column before restoring their exponents.
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void balance(ScaledPair<Real> &pair)
{
    using std::fabs;
    using std::frexp;
    using std::ldexp;
    const Real size = fabs(pair.x) > fabs(pair.y) ? fabs(pair.x) : fabs(pair.y);
    // Scaled paths use double mantissas, including for float outputs.
    const double bound = ldexp(1.0, DBL_MAX_EXP / 4);
    if (size != 0 && (size < 1.0 / bound || size > bound))
    {
        int e = 0;
        frexp(size, &e);
        pair.x = ldexp(pair.x, -e);
        pair.y = ldexp(pair.y, -e);
        pair.exponent += e;
    }
}

//! Multiply by a_m (x+i y), retaining the exponent even very close to a pole.
template <bool Scaled, typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void next_diagonal(ScaledPair<Real> &diag, const ScaledPair<Real> &xy, Real a)
{
    const Real re = a * (xy.x * diag.x - xy.y * diag.y);
    diag.y = a * (xy.y * diag.x + xy.x * diag.y);
    diag.x = re;
    if (Scaled)
    {
        diag.exponent += xy.exponent;
        balance(diag);
    }
}

//! Advance both column states in the same units.
template <bool Scaled, typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void next_column(
        ScaledPair<Real> &col,
        Factors<Real> c,
        Real z,
        Real r2)
{
    const Real next = c.a * z * col.x - c.b * r2 * col.y;
    col.y = col.x;
    col.x = next;
    if (Scaled)
    {
        balance(col);
    }
}

//! A power-of-two coordinate change multiplies each solid shell by 2^(l e).
template <bool Angular, typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    int scaled_point(const Real *q, double *p)
{
    using std::fabs;
    using std::frexp;
    using std::ldexp;
    int exponent = 0;
    if (!Angular)
    {
        double size = 0;
        for (int d = 0; d < 3; ++d)
        {
            size = fabs(q[d]) > size ? fabs(q[d]) : size;
        }
        frexp(size, &exponent);
    }
    for (int d = 0; d < 3; ++d)
    {
        p[d] = ldexp(double(q[d]), -exponent);
    }
    return exponent;
}

//! High-degree full shells, with one exponent per point and per recurrence.
template <bool Angular, typename Real, typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void scaled_values(
        int limit,
        const Real *q,
        const Factors<double> *table,
        std::size_t stride,
        Output *out)
{
    using std::ldexp;
    double p[3] = {};
    const int e = scaled_point<Angular>(q, p);
    const double r2 = Angular ? 1 : p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    ScaledPair<double> xy{p[0], p[1], 0};
    balance(xy);
    ScaledPair<double> diag{y00, 0, 0};
    for (int m = 0; m <= limit; ++m)
    {
        if (m > 0)
        {
            const double a = table ? table[std::size_t(m) * (m + 1) / 2 + m].a : factors<double>(m, m).a;
            next_diagonal<true>(diag, xy, a);
        }
        ScaledPair<double> col{1, 0, 0};
        for (int l = m; l <= limit; ++l)
        {
            if (l > m)
            {
                const Factors<double> c = table ? table[std::size_t(l) * (l + 1) / 2 + m] : factors<double>(l, m);
                next_column<true>(col, c, p[2], r2);
            }
            const int exponent = diag.exponent + col.exponent + e * l;
            const std::size_t j = (std::size_t(l) * l + (m == 0 ? 0 : 2 * m - 1)) * stride;
            out[j] = static_cast<Output>(ldexp(diag.x * col.x, exponent));
            if (m > 0)
            {
                out[j + stride] = static_cast<Output>(ldexp(diag.y * col.x, exponent));
            }
        }
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
