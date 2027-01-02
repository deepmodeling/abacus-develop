#include "source_base/module_math/module_ylm/kernels/ylm_op.h"

#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include <base/macros/macros.h>
#include <hip/hip_runtime.h>

namespace ModuleBase
{
static_assert(harmonics::low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

namespace
{
template <typename Real, int L>
__global__ void cal_ylm_real(
    int ng,
    int lmax,
    const Real *g,
    Real *ylm)
{
    const std::size_t ig = blockIdx.x * blockDim.x + threadIdx.x;
    if (ig >= static_cast<std::size_t>(ng))
    {
        return;
    }
    if (L == 0)
    {
        ylm[ig] = static_cast<Real>(harmonics::y00);
        return;
    }
    const double q[3] = {g[3 * ig], g[3 * ig + 1], g[3 * ig + 2]};
    harmonics::values<L>(lmax, q, nullptr, ng, ylm + ig);
}
} // namespace

template <typename FPTYPE>
void cal_ylm_real_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
    const base_device::DEVICE_GPU *,
    int ng,
    int lmax,
    const FPTYPE *g,
    FPTYPE *ylm)
{
    const int threads_per_block = 256;
    const int blocks = (ng + threads_per_block - 1) / threads_per_block;
    switch (lmax)
    {
    case 0:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 0>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 1:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 1>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 2:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 2>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 3:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 3>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 4:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 4>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 5:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 5>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    case 6:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, 6>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    default:
        hipLaunchKernelGGL(
            HIP_KERNEL_NAME(cal_ylm_real<FPTYPE, -1>), dim3(blocks), dim3(threads_per_block), 0, 0, ng, lmax, g, ylm);
        break;
    }

    hipCheckOnDebug();
}

template struct cal_ylm_real_op<float, base_device::DEVICE_GPU>;
template struct cal_ylm_real_op<double, base_device::DEVICE_GPU>;

} // namespace ModuleBase
