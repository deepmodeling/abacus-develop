#ifndef MODULE_BASE_YLM_ANGULAR_H
#define MODULE_BASE_YLM_ANGULAR_H

#include "source_base/module_math/module_ylm/ylm_coeff.h"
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

//! Angular gradients and Hessians are homogeneous of degrees -1 and -2.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void rescale_derivatives(
        int exponent,
        int count,
        Real *grad,
        Real *hess)
{
    using std::ldexp;
    for (int i = 0; i < 3 * count; ++i)
    {
        grad[i] = ldexp(grad[i], -exponent);
    }
    if (Order == 2)
    {
        for (int i = 0; i < 6 * count; ++i)
        {
            hess[i] = ldexp(hess[i], -2 * exponent);
        }
    }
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

//! Convert derivatives of R at the unit direction to Cartesian derivatives of Y.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void angular(
        int l,
        const Real *u,
        Real radius,
        Real *f)
{
    if (Order == 2)
    {
        constexpr int first[6] = {0, 0, 0, 1, 1, 2};
        constexpr int second[6] = {0, 1, 2, 1, 2, 2};
        for (int d = 0; d < 6; ++d)
        {
            const int i = first[d];
            const int j = second[d];
            const Real cross = u[i] * f[j + 1] + u[j] * f[i + 1] + (i == j ? f[0] : Real(0));
            f[d + 4] = (f[d + 4] - Real(l) * cross + Real(l) * Real(l + 2) * u[i] * u[j] * f[0]) / radius / radius;
        }
    }
    if (Order > 0)
    {
        for (int i = 0; i < 3; ++i)
        {
            f[i + 1] = (f[i + 1] - Real(l) * u[i] * f[0]) / radius;
        }
    }
    // Near an axis the radial diagonal loses precision to cancellation.
    // H u = -grad(Y)/r gives that entry from the two mixed derivatives.
    if (Order == 2 && l > low_lmax)
    {
        if (u[2] * u[2] > Real(0.5))
        {
            f[9] = -(f[3] / radius + u[0] * f[6] + u[1] * f[8]) / u[2];
        }
        else if (u[0] * u[0] > Real(0.5))
        {
            f[4] = -(f[1] / radius + u[1] * f[5] + u[2] * f[6]) / u[0];
        }
        else if (u[1] * u[1] > Real(0.5))
        {
            f[7] = -(f[2] / radius + u[0] * f[5] + u[2] * f[8]) / u[1];
        }
    }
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
        u[0] = u[2] = 0;
        u[1] = 1;
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
