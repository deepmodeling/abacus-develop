#ifndef MODULE_BASE_YLM_OP_H
#define MODULE_BASE_YLM_OP_H

#include "source_base/module_device/types.h"
#include "source_base/vector3.h"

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
    /// @param g - packed Cartesian vectors of length ng * 3
    ///
    /// Output Parameters
    /// @param ylm - output array of shape [(lmax + 1)^2, ng] in row-major order
    void operator()(
        const Device *ctx,
        int ng,
        int lmax,
        const FPTYPE *g,
        FPTYPE *ylm);
};

//! Compute angular derivatives for one axis (0..2) or all three axes (3) on the CPU.
template <typename Real>
void ylm_grad_cpu(
    int lmax,
    int ng,
    const Real *g,
    Real *grad,
    int axis);

//! Save the angular values used by the three-axis gradient kernel.
template <typename Real>
void ylm_value_grad(
    int lmax,
    int ng,
    const Real *g,
    Real *values,
    Real *grad);

/// @brief Host helper for Vector3<double> inputs and arbitrary matrix row stride.
void eval_ylm_real_cpu_vec3(
    const int ng,
    const int lmax,
    const std::int64_t row_stride,
    const Vector3<double> *g,
    double *ylm);

#if __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
template <typename FPTYPE>
struct cal_ylm_real_op<FPTYPE, base_device::DEVICE_GPU>
{
    void operator()(
        const base_device::DEVICE_GPU *ctx,
        int ng,
        int lmax,
        const FPTYPE *g,
        FPTYPE *ylm);
};

#endif // __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
} // namespace ModuleBase
#endif // MODULE_BASE_YLM_OP_H
