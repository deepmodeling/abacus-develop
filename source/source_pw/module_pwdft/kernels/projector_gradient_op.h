#ifndef PW_PROJECTOR_GRADIENT_OP_H
#define PW_PROJECTOR_GRADIENT_OP_H
#include "source_base/module_device/types.h"
#include "source_base/module_math/module_ylm/ylm_channel.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
namespace hamilt
{
//! Track the nonzero component range while checking the radial interpolation grid.
template <typename Real>
class ProjectorRange
{
  public:
    void velocity(Real v)
    {
        if (v != 0)
        {
            min_vel_ = std::min(min_vel_, std::abs(v));
        }
    }

    void include(Real x, Real y, Real z)
    {
        const Real a = std::abs(x);
        const Real b = std::abs(y);
        const Real c = std::abs(z);
        const Real xy = std::max(a, b);
        largest_ = std::max(largest_, std::max(xy, c));
        transverse_ = std::min(transverse_, xy);
        if (a != 0)
        {
            smallest_ = std::min(smallest_, a);
        }
        if (b != 0)
        {
            smallest_ = std::min(smallest_, b);
        }
        if (c != 0)
        {
            smallest_ = std::min(smallest_, c);
        }
    }

    //! Enclose both the Cartesian point and its unit direction after the velocity shift.
    bool extended(int lmax, Real tpiba, Real vmax) const
    {
        if (lmax == 0)
        {
            return false;
        }
        // A velocity can nearly cancel a nonzero component. At a zero component
        // the smallest nonzero velocity gives the lower bound instead.
        const Real margin = 16 * std::numeric_limits<Real>::epsilon();
        const Real shift = vmax * (1 + margin);
        const Real high = largest_ * tpiba * (1 + margin) + shift;
        const Real base = largest_ == 0 ? min_vel_ : smallest_ * tpiba * (1 - margin) - shift;
        const Real low = std::min(base, min_vel_ * (1 - margin));
        if (sizeof(Real) == sizeof(float) && lmax > ModuleBase::harmonics::fp32_safe_lmax)
        {
            // After binary rescaling the largest transverse coordinate is at
            // least 1/4 and every nonzero coordinate at least 1/32.
            const Real xy = transverse_ * tpiba * (1 - margin) - shift;
            return lmax > ModuleBase::harmonics::fp64_safe_lmax || low < high / 16 || xy < high / 2 ||
                   high > ModuleBase::harmonics::fp32_coord_max ||
                   low < Real(1) / ModuleBase::harmonics::fp32_coord_max;
        }
        const int bits = (std::numeric_limits<Real>::max_exponent - 28) / (lmax + 2);
        const Real bound = std::ldexp(Real(1), std::min(bits, 60));
        // Bound solid monomials and direction cosines separately. The radius is at most 2 * high.
        const Real lower = Real(1) / bound;
        const bool explicit_float = sizeof(Real) == sizeof(float) && lmax <= ModuleBase::harmonics::low_lmax;
        const Real min_unit = explicit_float ? std::min(lower, Real(ModuleBase::harmonics::fp32_unit_min)) : lower;
        const Real min_solid = explicit_float ? std::min(lower, Real(ModuleBase::harmonics::fp32_solid_min)) : lower;
        return lmax > ModuleBase::harmonics::fp64_safe_lmax || high > bound ||
               low < std::max(min_solid, Real(2) * high * min_unit);
    }

  private:
    Real smallest_ = std::numeric_limits<Real>::max();
    Real largest_ = 0;
    Real transverse_ = std::numeric_limits<Real>::max();
    Real min_vel_ = std::numeric_limits<Real>::max();
};

/** @brief Device projector assembly; metadata is [type,beta,l,lm,atom].
 * Orders 0, 1 and 2 return values, three gradients and nine gradient/Hessian blocks, respectively.
 */
template <typename Real, typename Device, int Order>
class proj_eval_op
{
  public:
    void operator()(
        int npw,
        int ld,
        int nkb,
        int nbeta,
        int nq,
        Real dq,
        Real tpiba,
        const int *metadata,
        const Real *q,
        const Real *vel,
        const Real *tab,
        const Real *derivative,
        const Real *second,
        const Real *moments,
        const std::complex<Real> *sk,
        std::complex<Real> *out,
        bool extended) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename Real, int Order>
class proj_eval_op<Real, base_device::DEVICE_GPU, Order>
{
  public:
    void operator()(
        int npw,
        int ld,
        int nkb,
        int nbeta,
        int nq,
        Real dq,
        Real tpiba,
        const int *metadata,
        const Real *q,
        const Real *vel,
        const Real *tab,
        const Real *derivative,
        const Real *second,
        const Real *moments,
        const std::complex<Real> *sk,
        std::complex<Real> *out,
        bool extended) const;
};
#endif

template <typename Real>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    Real gradient_interpolate(const Real *table, const Real position)
{
    const int index = static_cast<int>(position);
    const Real x = position - Real(index);
    return table[index] * (Real(1) - x) * (Real(2) - x) * (Real(3) - x) / Real(6) +
           table[index + 1] * x * (Real(2) - x) * (Real(3) - x) / Real(2) -
           table[index + 2] * x * (Real(1) - x) * (Real(3) - x) / Real(2) +
           table[index + 3] * x * (Real(1) - x) * (Real(2) - x) / Real(6);
}

/** @brief Use one regular polynomial for projector values and momentum derivatives near the origin. */
template <typename Real, int Order, bool Extended>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void origin_product(
        int l,
        int lm,
        const Real *q,
        Real s,
        const Real *mom,
        Real *out)
{
    Real harmonic[ModuleBase::harmonics::width<Order>()] = {};
    if (Extended && l <= 1)
    {
        ModuleBase::harmonics::channel<Real, Order, false>(l, lm, q, harmonic);
    }
    else if (Extended &&
             !(sizeof(Real) == sizeof(double) && s <= 4 && ModuleBase::harmonics::regular_product(l, q[0], q[1], q[2])))
    {
        ModuleBase::harmonics::at_point<Real, Order, false>(l, lm, q, Real(1), harmonic);
    }
    else if (sizeof(Real) == sizeof(float) && l > ModuleBase::harmonics::fp32_safe_lmax)
    {
        const Real x = std::fabs(q[0]);
        const Real y = std::fabs(q[1]);
        const Real z = std::fabs(q[2]);
        const Real xy = x > y ? x : y;
        const Real size = xy > z ? xy : z;
        int shift = 0;
        std::frexp(size, &shift);
        ModuleBase::harmonics::shifted_channel<Real, Order>(l, lm, q, shift, harmonic);
    }
    else
    {
        ModuleBase::harmonics::regular_channel<Real, Order, false>(l, lm, q, Real(1), harmonic);
    }
    Real u = mom[4];
    Real du = Real(0);
    Real d2u = Real(0);
    // Differentiate the same polynomial in |q|^2 so ordinary projector values and RT-TDDFT derivatives stay consistent.
    for (int n = 3; n >= 0; --n)
    {
        if (Order == 2)
        {
            d2u = d2u * s + Real(2) * du;
        }
        if (Order > 0)
        {
            du = du * s + u;
        }
        u = u * s + mom[n];
    }
    out[0] = u * harmonic[0];
    if (Order > 0)
    {
        for (int i = 0; i < 3; ++i)
        {
            out[1 + i] = u * harmonic[1 + i] + Real(2) * du * q[i] * harmonic[0];
        }
    }
    if (Order == 2)
    {
        constexpr int ai[6] = {0, 0, 0, 1, 1, 2};
        constexpr int aj[6] = {0, 1, 2, 1, 2, 2};
        for (int d = 0; d < 6; ++d)
        {
            const int i = ai[d];
            const int j = aj[d];
            const Real delta = i == j ? harmonic[0] : Real(0);
            out[4 + d] = u * harmonic[4 + d] +
                         Real(2) * du * (q[i] * harmonic[j + 1] + q[j] * harmonic[i + 1] + delta) +
                         Real(4) * d2u * q[i] * q[j] * harmonic[0];
        }
    }
}

//! Type-level projector evaluation supplies the Cartesian momentum directly.
template <typename Real, int Order>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void projector_origin(
        int l,
        int lm,
        const Real *q,
        const Real *mom,
        Real *out)
{
    const Real s = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    // A nonzero momentum can have a squared norm that rounds to zero.
    if (Order == 0 && l > 1 && q[0] == 0 && q[1] == 0 && q[2] == 0)
    {
        out[0] = Real(0);
        return;
    }
    origin_product<Real, Order, true>(l, lm, q, s, mom, out);
}

/** @brief Share radial and angular intermediates through the requested momentum derivative order. */
template <typename Real, int Order, bool Extended>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void radial_product(
        int l,
        int lm,
        const Real *q,
        Real dq,
        const Real *radial,
        const Real *first,
        const Real *second,
        const Real *mom,
        Real *value)
{
    const Real r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    const Real radius = sqrt(r2);
    // Use the dimensionless |q|rmax bound to select one regular origin representation for every derivative order.
    if (radius * mom[5] < Real(0.05))
    {
        origin_product<Real, Order, Extended>(l, lm, q, r2, mom, value);
        return;
    }
    constexpr int count = ModuleBase::harmonics::width<Order>();
    Real harmonic[count] = {};
    const Real inv_radius = Real(1) / radius;
    const Real u[3] = {q[0] * inv_radius, q[1] * inv_radius, q[2] * inv_radius};
    if (Extended && !ModuleBase::harmonics::regular_unit(l, u))
    {
        ModuleBase::harmonics::at_point<Real, Order, true>(l, lm, u, radius, harmonic);
    }
    else
    {
        ModuleBase::harmonics::regular_channel<Real, Order, true>(l, lm, u, inv_radius, harmonic);
    }
    const Real position = radius / dq;
    const Real f = gradient_interpolate(radial, position);
    value[0] = f * harmonic[0];
    if (Order > 0)
    {
        const Real df = gradient_interpolate(first, position);
        for (int i = 0; i < 3; ++i)
        {
            value[1 + i] = harmonic[0] * df * u[i] + f * harmonic[1 + i];
        }
        if (Order == 2)
        {
            constexpr int ai[6] = {0, 0, 0, 1, 1, 2};
            constexpr int aj[6] = {0, 1, 2, 1, 2, 2};
            const Real d2f = gradient_interpolate(second, position);
            for (int d = 0; d < 6; ++d)
            {
                const int i = ai[d];
                const int j = aj[d];
                const Real ui = u[i];
                const Real uj = u[j];
                const Real delta = i == j ? Real(1) : Real(0);
                value[4 + d] = harmonic[0] * (d2f * ui * uj + df * (delta - ui * uj) * inv_radius) +
                               df * (ui * harmonic[j + 1] + uj * harmonic[i + 1]) + f * harmonic[4 + d];
            }
        }
    }
}

template <typename Real, typename Complex, int Order, bool Extended>
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void projector_elem(
        const int ig,
        const int projector,
        const int npw,
        const int ld,
        const int nkb,
        const int nbeta,
        const int nq,
        const Real dq,
        const Real tpiba,
        const int *metadata,
        const Real *q,
        const Real *vel,
        const Real *tab,
        const Real *derivative,
        const Real *second,
        const Real *moments,
        const Complex *sk,
        Complex *out)
{
    const int *meta = metadata + 5 * static_cast<std::int64_t>(projector);
    const int l = meta[2];
    const int lm = meta[3];
    Real momentum[3];
    for (int d = 0; d < 3; ++d)
    {
        momentum[d] = q[3 * static_cast<std::int64_t>(ig) + d];
        if (vel != nullptr)
        {
            // Convert the owning atom's Hartree-unit velocity to the reciprocal-grid units of q before subtracting it.
            momentum[d] -= vel[3 * static_cast<std::int64_t>(meta[4]) + d] / tpiba;
        }
    }
    const std::int64_t radial_offset = (static_cast<std::int64_t>(meta[0]) * nbeta + meta[1]) * nq;
    const int phase_index = l % 4;
    const Complex phase =
        phase_index == 0 ? Complex(1, 0)
                         : (phase_index == 1 ? Complex(0, -1) : (phase_index == 2 ? Complex(-1, 0) : Complex(0, 1)));
    // Keep the original translation phase: the omitted atom-common shift phase cancels in each projector outer product.
    const std::int64_t structure_index = static_cast<std::int64_t>(meta[4]) * npw + ig;
    const std::int64_t mom_offset = (static_cast<std::int64_t>(meta[0]) * nbeta + meta[1]) * 6;
    const Real physical_q[3] = {momentum[0] * tpiba, momentum[1] * tpiba, momentum[2] * tpiba};
    const Real *radial = tab + radial_offset;
    const Real *first = Order > 0 ? derivative + radial_offset : nullptr;
    const Real *radial_d2 = Order == 2 ? second + radial_offset : nullptr;
    const Real *mom = moments + mom_offset;
    constexpr int count = ModuleBase::harmonics::width<Order>();
    Real value[count] = {};
    radial_product<Real, Order, Extended>(l, lm, physical_q, dq, radial, first, radial_d2, mom, value);
    // RT-TDDFT inertia consumes gradients followed by Hessians from the same angular recurrence.
    constexpr int first_out = Order == 0 ? 0 : 1;
    for (int d = first_out; d < count; ++d)
    {
        const std::int64_t offset = (static_cast<std::int64_t>(d - first_out) * nkb + projector) * ld + ig;
        out[offset] = value[d] * sk[structure_index] * phase;
    }
}
} // namespace hamilt
#endif
