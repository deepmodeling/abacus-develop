#ifndef MODULE_BASE_MATH_MULTI_DEVICE_H
#define MODULE_BASE_MATH_MULTI_DEVICE_H

#include "source_base/module_device/types.h"
#include "source_base/vector3.h"

#include <complex>
#include <cstdint>

namespace ModuleBase
{

template <typename FPTYPE, typename Device>
struct cal_ylm_real_op
{
    /// @brief Evaluate real spherical harmonics Y_lm(g / |g|) up to l = lmax
    /// via Cartesian regular solid-harmonic recurrence (Condon-Shortley phase).
    ///
    /// Input Parameters
    /// @param ctx - device context
    /// @param ng - number of input vectors
    /// @param lmax - maximum angular momentum
    /// @param SQRT2 - ModuleBase::SQRT2 (retained for interface compatibility)
    /// @param PI - ModuleBase::PI (retained for interface compatibility)
    /// @param PI_HALF - ModuleBase::PI_HALF (retained for interface compatibility)
    /// @param FOUR_PI - ModuleBase::FOUR_PI
    /// @param SQRT_INVERSE_FOUR_PI - ModuleBase::SQRT_INVERSE_FOUR_PI
    /// @param g - packed Cartesian vectors of length ng * 3
    /// @param p - unused legacy scratch pointer (may be nullptr)
    ///
    /// Output Parameters
    /// @param ylm - output array of shape [(lmax + 1)^2, ng] in row-major order
    void operator()(
        const Device *ctx,
        const int &ng,
        const int &lmax,
        const FPTYPE &SQRT2,
        const FPTYPE &PI,
        const FPTYPE &PI_HALF,
        const FPTYPE &FOUR_PI,
        const FPTYPE &SQRT_INVERSE_FOUR_PI,
        const FPTYPE *g,
        FPTYPE *p,
        FPTYPE *ylm);
};

/// @brief Host helper for Vector3<double> inputs and arbitrary matrix row stride.
void eval_ylm_real_cpu_vec3(
    const int ng,
    const int lmax,
    const std::int64_t row_stride,
    const double four_pi,
    const double sqrt_inverse_four_pi,
    const Vector3<double> *g,
    double *ylm);

#if __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
template <typename FPTYPE>
struct cal_ylm_real_op<FPTYPE, base_device::DEVICE_GPU>
{
    void operator()(
        const base_device::DEVICE_GPU *ctx,
        const int &ng,
        const int &lmax,
        const FPTYPE &SQRT2,
        const FPTYPE &PI,
        const FPTYPE &PI_HALF,
        const FPTYPE &FOUR_PI,
        const FPTYPE &SQRT_INVERSE_FOUR_PI,
        const FPTYPE *g,
        FPTYPE *p,
        FPTYPE *ylm);
};

#endif // __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
} // namespace ModuleBase
#endif // MODULE_BASE_MATH_MULTI_DEVICE_H
