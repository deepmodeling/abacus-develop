#ifndef MODULE_BASE_YLM_ANGULAR_H
#define MODULE_BASE_YLM_ANGULAR_H

#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cfloat>
#include <cmath>
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
//! Return the unit direction and the radius of q scaled by 2^(-exponent).
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    Real direction(const Real *q, Real *u, int *exponent)
{
    using std::fabs;
    using std::frexp;
    using std::ldexp;
    using std::sqrt;
    const Real xy = fabs(q[0]) > fabs(q[1]) ? fabs(q[0]) : fabs(q[1]);
    const Real scale = xy > fabs(q[2]) ? xy : fabs(q[2]);
    constexpr Real smallest = sizeof(Real) == sizeof(float) ? FLT_MIN : DBL_MIN;
    constexpr Real largest = sizeof(Real) == sizeof(float) ? FLT_MAX : DBL_MAX;
    if (scale >= sqrt(smallest) && scale <= Real(0.5) * sqrt(largest))
    {
        *exponent = 0;
        const Real r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
        const Real r = sqrt(r2);
        const Real inv = Real(1) / r;
        for (int i = 0; i < 3; ++i)
        {
            u[i] = q[i] * inv;
        }
        return r;
    }
    // Keep both the radius and its reciprocal representable until the final derivative.
    frexp(scale, exponent);
    const Real x = ldexp(q[0], -*exponent);
    const Real y = ldexp(q[1], -*exponent);
    const Real z = ldexp(q[2], -*exponent);
    const Real norm = sqrt(x * x + y * y + z * z);
    u[0] = x / norm;
    u[1] = y / norm;
    u[2] = z / norm;
    return norm;
}

//! Packed derivatives are value, x, y, z, xx, xy, xz, yy, yz, zz.
template <int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    constexpr int width()
{
    static_assert(Order >= 0 && Order <= 2, "Unsupported harmonic derivative order");
    return Order == 2 ? 10 : (Order == 1 ? 4 : 1);
}

//! Select an axis only in the small caps where radial subtraction loses precision.
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    int polar_axis(const Real *u)
{
    const Real cap = sizeof(Real) == sizeof(float) ? Real(0.999) : Real(0.999999);
    return std::fabs(u[2]) > cap ? 2 : std::fabs(u[0]) > cap ? 0 : std::fabs(u[1]) > cap ? 1 : -1;
}

//! Recover the axial entries from homogeneity with fixed Cartesian indices.
template <int Axis, int Order, typename Number>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void polar_project(const Number *u, Number *f)
{
    constexpr int a = (Axis + 1) % 3;
    constexpr int b = (Axis + 2) % 3;
    f[1 + Axis] = -(u[a] * f[1 + a] + u[b] * f[1 + b]) / u[Axis];
    if (Order == 2)
    {
        constexpr int idx[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
        constexpr int ax = idx[Axis][a];
        constexpr int bx = idx[Axis][b];
        constexpr int ab = idx[a][b];
        f[ax] = -(f[1 + a] + u[a] * f[idx[a][a]] + u[b] * f[ab]) / u[Axis];
        f[bx] = -(f[1 + b] + u[a] * f[ab] + u[b] * f[idx[b][b]]) / u[Axis];
        f[idx[Axis][Axis]] = -(f[1 + Axis] + u[a] * f[ax] + u[b] * f[bx]) / u[Axis];
    }
}

//! Project at unit radius. Use u.G=0 and K.u=-G before restoring radial units.
template <typename Number, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void project(
        int l,
        const Number *u,
        int axis,
        Number *f)
{
    if (Order == 2)
    {
        constexpr int first[6] = {0, 0, 0, 1, 1, 2};
        constexpr int second[6] = {0, 1, 2, 1, 2, 2};
        for (int d = 0; d < 6; ++d)
        {
            const int i = first[d];
            const int j = second[d];
            const Number cross = u[i] * f[j + 1] + u[j] * f[i + 1] + (i == j ? f[0] : Number{});
            f[d + 4] = f[d + 4] - l * cross + (l * u[i]) * ((l + 2) * u[j]) * f[0];
        }
    }
    for (int i = 0; i < 3; ++i)
    {
        f[i + 1] = f[i + 1] - l * u[i] * f[0];
    }
    switch (axis)
    {
    case 0:
        return polar_project<0, Order>(u, f);
    case 1:
        return polar_project<1, Order>(u, f);
    case 2:
        return polar_project<2, Order>(u, f);
    }
}

//! Restore radial units while retaining each component's binary exponent.
template <int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void scaled_angular(
        int l,
        const Scaled *u,
        Scaled radius,
        int axis,
        Scaled *f)
{
    if (Order == 0)
    {
        return;
    }
    project<Scaled, Order>(l, u, axis, f);
    for (int i = 1; i < 4; ++i)
    {
        f[i] = f[i] / radius;
    }
    if (Order == 2)
    {
        for (int i = 4; i < 10; ++i)
        {
            f[i] = f[i] / radius / radius;
        }
    }
}

//! The double cross product removes the radial derivative without subtracting
//! nearly equal axial terms. The input is a unit direction.
template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void tangent_grad(const Real *u, Real inv, Real *f)
{
    const Real x = u[1] * f[3] - u[2] * f[2];
    const Real y = u[2] * f[1] - u[0] * f[3];
    const Real z = u[0] * f[2] - u[1] * f[1];
    f[1] = (y * u[2] - z * u[1]) * inv;
    f[2] = (z * u[0] - x * u[2]) * inv;
    f[3] = (x * u[1] - y * u[0]) * inv;
}

//! Ordinary directions have a representable reciprocal radius.
template <int Order, typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void scale_angular(Real inv, Real *out)
{
    for (int i = 1; i < width<Order>(); ++i)
    {
        out[i] *= inv;
        if (i >= 4)
        {
            out[i] *= inv;
        }
    }
}

//! Only the axis choice uses rounded direction cosines.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline int scaled_axis(const Scaled *u)
{
    const double unit[3] = {value(u[0]), value(u[1]), value(u[2])};
    return polar_axis(unit);
}

//! Store only the requested angular component, or all Cartesian components.
template <int Axis, bool Angular, typename Real, typename Output>
void store_grad(
    int l,
    int lm,
    int i,
    Real derivative,
    const Real *v,
    const Real *u,
    Real inv,
    std::size_t stride,
    std::size_t pitch,
    Output *out)
{
    if (Axis == 3 || Axis == i)
    {
        const Real result = Angular ? (derivative - Real(l) * u[i] * v[lm]) * inv : derivative;
        out[lm * stride + (Axis == 3 ? i * pitch : 0)] = static_cast<Output>(result);
    }
}

//! The batch convention at zero momentum is the positive y direction.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline void batch_direction(const double *q, double *u)
{
    if (q[0] != 0 || q[1] != 0 || q[2] != 0)
    {
        int exponent = 0;
        direction(q, u, &exponent);
    }
    else
    {
        u[0] = 0;
        u[2] = 0;
        u[1] = 1;
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
