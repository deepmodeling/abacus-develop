#include "source_base/kernels/math_ylm_op.h"

#include <base/macros/macros.h>
#include <cstdint>
#include <hip/hip_runtime.h>

namespace ModuleBase
{

namespace
{

struct YlmGpuPoint
{
    std::int64_t ig = 0;
    std::int64_t stride = 0;
    double four_pi = 0.0;
    double two_pi = 0.0;
    double c_cur = 1.0;
    double s_cur = 0.0;
};

template <typename FPTYPE>
__device__ void store_ylm_channel_gpu(
    const int l,
    const int m,
    const double pi_val,
    const YlmGpuPoint &pt,
    FPTYPE *ylm)
{
    const double two_l_plus_1 = static_cast<double>(2 * l + 1);
    const std::int64_t base_lm = static_cast<std::int64_t>(l * l);
    if (m == 0)
    {
        const double ratio0 = two_l_plus_1 / pt.four_pi;
        const double norm0 = sqrt(ratio0);
        ylm[base_lm * pt.stride + pt.ig] = static_cast<FPTYPE>(norm0 * pi_val);
        return;
    }

    const double ratiom = two_l_plus_1 / pt.two_pi;
    const double scale = sqrt(ratiom) * pi_val;
    const std::int64_t lm_cos = base_lm + static_cast<std::int64_t>(2 * m - 1);
    const std::int64_t lm_sin = lm_cos + 1;
    ylm[lm_cos * pt.stride + pt.ig] = static_cast<FPTYPE>(scale * pt.c_cur);
    ylm[lm_sin * pt.stride + pt.ig] = static_cast<FPTYPE>(scale * pt.s_cur);
}

template <typename FPTYPE>
__global__ void cal_ylm_real(
    const int ng,
    const int lmax,
    const FPTYPE FOUR_PI,
    const FPTYPE SQRT_INVERSE_FOUR_PI,
    const FPTYPE *g,
    FPTYPE *ylm)
{
    const int ig = blockIdx.x * blockDim.x + threadIdx.x;
    if (ig >= ng)
    {
        return;
    }

    if (lmax == 0)
    {
        ylm[ig] = SQRT_INVERSE_FOUR_PI;
        return;
    }

    const std::int64_t g_offset = static_cast<std::int64_t>(ig) * 3;
    const double gx = static_cast<double>(g[g_offset]);
    const double gy = static_cast<double>(g[g_offset + 1]);
    const double gz = static_cast<double>(g[g_offset + 2]);
    const double norm2 = gx * gx + gy * gy + gz * gz;
    const double norm = sqrt(norm2);

    double ux = 0.0;
    double uy = (gy >= 0.0) ? 1.0 : -1.0;
    double uz = 0.0;
    if (norm >= 1.0e-9)
    {
        const double inv_r = 1.0 / norm;
        ux = gx * inv_r;
        uy = gy * inv_r;
        uz = gz * inv_r;
    }

    YlmGpuPoint pt;
    pt.ig = static_cast<std::int64_t>(ig);
    pt.stride = static_cast<std::int64_t>(ng);
    pt.four_pi = static_cast<double>(FOUR_PI);
    pt.two_pi = 0.5 * pt.four_pi;

    double diag_pi = 1.0;
    for (int m = 0; m <= lmax; ++m)
    {
        if (m > 0)
        {
            const double c_prev = pt.c_cur;
            const double s_prev = pt.s_cur;
            pt.c_cur = ux * c_prev - uy * s_prev;
            pt.s_cur = uy * c_prev + ux * s_prev;

            const double ratio_m = static_cast<double>(2 * m - 1) / static_cast<double>(2 * m);
            diag_pi = -sqrt(ratio_m) * diag_pi;
        }

        double pi_prev2 = diag_pi;
        store_ylm_channel_gpu(m, m, pi_prev2, pt, ylm);

        if (m + 1 > lmax)
        {
            continue;
        }

        const int l1 = m + 1;
        const double two_m_plus_1 = static_cast<double>(2 * m + 1);
        double pi_prev1 = sqrt(two_m_plus_1) * uz * pi_prev2;
        store_ylm_channel_gpu(l1, m, pi_prev1, pt, ylm);

        for (int l = m + 2; l <= lmax; ++l)
        {
            const double denom = static_cast<double>((l - m) * (l + m));
            const double num_b = static_cast<double>((l - m - 1) * (l + m - 1));
            const double b_ratio = num_b / denom;
            const double a_lm = static_cast<double>(2 * l - 1) / sqrt(denom);
            const double b_lm = sqrt(b_ratio);
            const double pi_cur = a_lm * uz * pi_prev1 - b_lm * pi_prev2;
            store_ylm_channel_gpu(l, m, pi_cur, pt, ylm);
            pi_prev2 = pi_prev1;
            pi_prev1 = pi_cur;
        }
    }
}

} // namespace

template <typename FPTYPE>
void cal_ylm_real_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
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
    FPTYPE *ylm)
{
    (void)ctx;
    (void)SQRT2;
    (void)PI;
    (void)PI_HALF;
    (void)p;

    if (ng <= 0 || lmax < 0)
    {
        return;
    }

    const int threads_per_block = 256;
    const int blocks = (ng + threads_per_block - 1) / threads_per_block;
    hipLaunchKernelGGL(
        HIP_KERNEL_NAME(cal_ylm_real<FPTYPE>),
        dim3(blocks),
        dim3(threads_per_block),
        0,
        0,
        ng,
        lmax,
        FOUR_PI,
        SQRT_INVERSE_FOUR_PI,
        g,
        ylm);

    hipCheckOnDebug();
}

template struct cal_ylm_real_op<float, base_device::DEVICE_GPU>;
template struct cal_ylm_real_op<double, base_device::DEVICE_GPU>;

} // namespace ModuleBase
