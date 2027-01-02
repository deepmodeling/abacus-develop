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
//! Degree limits for the fixed range checks, allowing two extra powers for projection.
constexpr int fp32_safe_lmax = 10;
constexpr int fp64_safe_lmax = 48;
//! Upper bound for direct single-precision Cartesian products.
constexpr double fp32_coord_max = 1024.0;
//! Through l=6 the minimum nonzero products are 2^-120 for six Cartesian
//! factors and 2^-112 for eight direction factors in the angular Hessian.
constexpr float fp32_solid_min = 1.0f / 1048576;
constexpr float fp32_unit_min = 1.0f / 16384;
//! 2^160 leaves at least 62 exponent bits for coefficients in products of six doubles.
constexpr double fp64_solid_max = 1.4615016373309029e48;

//! For r <= 2, the two product bounds imply |u_i| > 2^-34 and 2^-18, respectively.
constexpr int fp64_low_lmax = 24;
constexpr double low_product_min = 1.0 / 4294967296.0;
constexpr double product_min = 1.0 / 65536;
//! On the unit sphere, |xyz| > 2^-18 bounds every direction cosine away from zero.
constexpr double unit_product_min = 1.0 / 262144;

//! Leave room for the column coefficients and two Cartesian derivatives.
//! A zero coordinate contributes no small nonzero products.
template <bool Angular, typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    bool wide_range(int l, const Real *q)
{
    const Real x = std::fabs(q[0]);
    const Real y = std::fabs(q[1]);
    const Real z = std::fabs(q[2]);
    // In double, |q_i| in [2^-9,2^9] gives |u_i| > 2^-19, so even
    // 50 direction factors stay normal. Only low-degree unit directions
    // reach this check in float. Higher degrees use wide_column.
    constexpr bool single = sizeof(Real) == sizeof(float);
    if (single || l <= fp64_safe_lmax)
    {
        constexpr double low_max = Angular ? 1e18 : fp64_solid_max;
        const Real hi = single ? Real(fp32_coord_max) : (l <= low_lmax ? Real(low_max) : Real(512));
        const Real lo = single ? Real(fp32_unit_min) : 1 / hi;
        if (x > hi || y > hi || z > hi)
        {
            return true;
        }
        if (x >= lo && y >= lo && z >= lo)
        {
            return false;
        }
        return (x != 0 && x < lo) || (y != 0 && y < lo) || (z != 0 && z < lo);
    }
    // A radial column can grow by sqrt((2l+1) binom(l+m,2m)) at a pole.
    const int bound = (DBL_MAX_EXP - 20) / l - 2;
    if (bound < 1)
    {
        return true;
    }
    const Real limit = std::ldexp(Real(1), bound);
    const Real max_xy = x > y ? x : y;
    const Real largest = max_xy > z ? max_xy : z;
    const Real floor = (largest > 1 ? largest : Real(1)) / limit;
    return largest > limit || (x != 0 && x < floor) || (y != 0 && y < floor) || (z != 0 && z < floor);
}

//! Check Cartesian products after the caller has established r <= 2.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool regular_product(
        int l,
        double x,
        double y,
        double z)
{
    const double threshold = l <= fp64_low_lmax ? low_product_min : product_min;
    return l <= fp64_safe_lmax && std::fabs(x * y * z) > threshold;
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool regular_point(
        int l,
        double x,
        double y,
        double z)
{
    return std::fabs(x) + std::fabs(y) + std::fabs(z) <= 2 && regular_product(l, x, y, z);
}

//! On a unit vector the absolute product bounds every component from below.
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    bool regular_unit(int l, const Real *u)
{
    return sizeof(Real) == sizeof(double) && l <= fp64_safe_lmax && std::fabs(u[0] * u[1] * u[2]) > unit_product_min;
}

//! Consult the original input if a component vanished during normalization.
template <int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool wide_direction(int l, const double *q, const double *u)
{
    // The l=1 values are linear, but their angular gradients contain products of two direction cosines.
    if (Order == 0 && l <= 1)
    {
        return false;
    }
    return !regular_unit(l, u) && wide_range<true>(l, q);
}

//! Bound all neighboring columns before using a common float exponent.
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    bool wide_column(
        int l,
        int m,
        Real big,
        Real small,
        Real z,
        int shift,
        bool angular)
{
    const int last = m + 2 < l ? m + 2 : l;
    int e = 0;
    int es = 0;
    int ez = 0;
    std::frexp(big, &e);
    std::frexp(small, &es);
    std::frexp(z, &ez);
    // Include both neighbors for all orders so they take the same path.
    // After a Cartesian shift the radius can be as small as 1/2.
    const int low = small == 0 ? e : es;
    const int power = big > 0 ? (last - 1) * (e - 1 - shift) + low - 1 - shift : 0;
    const int column = angular ? 0 : l - last;
    const int axial = z == 0 || ez > shift ? 0 : shift + 1 - ez;
    return power - column - axial < FLT_MIN_EXP + 13;
}

//! Independent exponents keep a small sine component even when the cosine is large.
struct Scaled
{
    double frac;
    int exp;
};

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled shifted(double x, int e)
{
    int shift = 0;
    const double f = std::frexp(x, &shift);
    return {f, e + shift};
}
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled scaled(double x)
{
    return shifted(x, 0);
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline double value(Scaled x)
{
    return std::ldexp(x.frac, x.exp);
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator-(Scaled a)
{
    return {-a.frac, a.exp};
}
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator+(Scaled a, Scaled b)
{
    if (a.frac == 0)
    {
        return b;
    }
    if (b.frac == 0)
    {
        return a;
    }
    if (a.exp < b.exp)
    {
        const Scaled temp = a;
        a = b;
        b = temp;
    }
    const int gap = b.exp - a.exp;
    const double sum = a.frac + std::ldexp(b.frac, gap);
    return shifted(sum, a.exp);
}
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator-(Scaled a, Scaled b)
{
    return a + (-b);
}
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator*(Scaled a, Scaled b)
{
    const double product = a.frac * b.frac;
    const int e = a.exp + b.exp;
    return shifted(product, e);
}
//! Only bounded recurrence and lowering coefficients use this overload.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator*(double c, Scaled a)
{
    const double product = c * a.frac;
    return shifted(product, a.exp);
}
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled operator/(Scaled a, Scaled b)
{
    const double ratio = a.frac / b.frac;
    const int e = a.exp - b.exp;
    return shifted(ratio, e);
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled squared_norm(const Scaled *p)
{
    return p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
}

//! Make the exponent even before taking the square root.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled scaled_sqrt(Scaled s)
{
    const int odd = s.exp & 1;
    const double square = odd ? 2 * s.frac : s.frac;
    const double mantissa = std::sqrt(square);
    const int e = (s.exp - odd) / 2;
    return shifted(mantissa, e);
}

//! Normalize in place before rounding any direction cosine to the output format.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled scaled_direction(Scaled *p)
{
    const Scaled radius = scaled_sqrt(squared_norm(p));
    for (int i = 0; i < 3; ++i)
    {
        p[i] = p[i] / radius;
    }
    return radius;
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline void advance_diag(
        Scaled &re,
        Scaled &im,
        const Scaled *p,
        double a)
{
    const Scaled next = a * (p[0] * re - p[1] * im);
    im = a * (p[1] * re + p[0] * im);
    re = next;
}

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline Scaled advance_col(
        Factors<double> c,
        Scaled z,
        Scaled r2,
        Scaled prev,
        Scaled older)
{
    return c.a * z * prev - c.b * r2 * older;
}

//! One column per m. Only the final output is rounded to the destination precision.
template <typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void scaled_values(
        int limit,
        const Scaled *p,
        Scaled r2,
        const Factors<double> *table,
        std::size_t stride,
        Output *out)
{
    Scaled re = scaled(y00);
    Scaled im = {};
    for (int m = 0; m <= limit; ++m)
    {
        if (m > 0)
        {
            const double a = table ? table[std::size_t(m) * (m + 1) / 2 + m].a : factors<double>(m, m).a;
            advance_diag(re, im, p, a);
        }
        Scaled x = re;
        Scaled y = im;
        Scaled old_x = {};
        Scaled old_y = {};
        for (int l = m; l <= limit; ++l)
        {
            if (l > m)
            {
                const Factors<double> c = table ? table[std::size_t(l) * (l + 1) / 2 + m] : factors<double>(l, m);
                const Scaled nx = advance_col(c, p[2], r2, x, old_x);
                const Scaled ny = advance_col(c, p[2], r2, y, old_y);
                old_x = x;
                old_y = y;
                x = nx;
                y = ny;
            }
            const std::size_t j = (std::size_t(l) * l + (m == 0 ? 0 : 2 * m - 1)) * stride;
            out[j] = static_cast<Output>(value(x));
            if (m > 0)
            {
                out[j + stride] = static_cast<Output>(value(y));
            }
        }
    }
}

template <typename Output>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__ __noinline__
#endif
    void wide_batch(
        int limit,
        const double *q,
        const Factors<double> *table,
        std::size_t stride,
        Output *out)
{
    Scaled u[3] = {scaled(q[0]), scaled(q[1]), scaled(q[2])};
    if (q[0] == 0 && q[1] == 0 && q[2] == 0)
    {
        u[1] = scaled(1);
    }
    else
    {
        scaled_direction(u);
    }
    scaled_values(limit, u, scaled(1), table, stride, out);
}
} // namespace harmonics
} // namespace ModuleBase
#endif
