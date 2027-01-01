#include "source_base/module_math/module_ylm/kernels/ylm_op.h"

#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include <base/macros/macros.h>
#include <cuda_runtime.h>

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
        cal_ylm_real<FPTYPE, 0><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 1:
        cal_ylm_real<FPTYPE, 1><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 2:
        cal_ylm_real<FPTYPE, 2><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 3:
        cal_ylm_real<FPTYPE, 3><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 4:
        cal_ylm_real<FPTYPE, 4><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 5:
        cal_ylm_real<FPTYPE, 5><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    case 6:
        cal_ylm_real<FPTYPE, 6><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    default:
        cal_ylm_real<FPTYPE, -1><<<blocks, threads_per_block>>>(ng, lmax, g, ylm);
        break;
    }

    CHECK_CUDA_SYNC();
}

template struct cal_ylm_real_op<float, base_device::DEVICE_GPU>;
template struct cal_ylm_real_op<double, base_device::DEVICE_GPU>;

} // namespace ModuleBase
