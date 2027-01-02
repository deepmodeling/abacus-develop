#include "source_pw/module_pwdft/kernels/stress_op.h"

#include <complex>

#include <base/macros/macros.h>
#include <hip/hip_runtime.h>
#include <hipcub/hipcub.hpp>
#include <thrust/complex.h>

#define THREADS_PER_BLOCK 256

namespace hamilt
{

template <typename FPTYPE>
__global__ void cal_force_npw(
    const thrust::complex<FPTYPE> *psiv,
    const FPTYPE *gv,
    const FPTYPE *rhocgigg_vec,
    FPTYPE *force,
    const FPTYPE *tau,
    const int npw,
    const FPTYPE omega,
    const FPTYPE tpiba)
{
    const double TWO_PI = 2.0 * 3.14159265358979323846;
    const int ia = blockIdx.x;
    const FPTYPE pos_x = tau[ia * 3];
    const FPTYPE pos_y = tau[ia * 3 + 1];
    const FPTYPE pos_z = tau[ia * 3 + 2];

    FPTYPE t_force0 = 0;
    FPTYPE t_force1 = 0;
    FPTYPE t_force2 = 0;
    for (int ig = threadIdx.x; ig < npw; ig += blockDim.x)
    {
        const thrust::complex<FPTYPE> psiv_conj = conj(psiv[ig]);

        const FPTYPE gx = gv[ig * 3];
        const FPTYPE gy = gv[ig * 3 + 1];
        const FPTYPE gz = gv[ig * 3 + 2];
        const FPTYPE arg = TWO_PI * (gx * pos_x + gy * pos_y + gz * pos_z);
        const FPTYPE sinp = sin(arg);
        const FPTYPE cosp = cos(arg);
        const thrust::complex<FPTYPE> expiarg = thrust::complex<FPTYPE>(sinp, cosp);

        const thrust::complex<FPTYPE> tmp_var = psiv_conj * expiarg * tpiba * omega * rhocgigg_vec[ig];

        const thrust::complex<FPTYPE> ipol0 = tmp_var * gx;
        t_force0 += ipol0.real();

        const thrust::complex<FPTYPE> ipol1 = tmp_var * gy;
        t_force1 += ipol1.real();

        const thrust::complex<FPTYPE> ipol2 = tmp_var * gz;
        t_force2 += ipol2.real();
    }
    using BlockReduce = hipcub::BlockReduce<FPTYPE, THREADS_PER_BLOCK>;
    __shared__ typename BlockReduce::TempStorage storage;

    const FPTYPE force0 = BlockReduce(storage).Sum(t_force0);
    __syncthreads();
    const FPTYPE force1 = BlockReduce(storage).Sum(t_force1);
    __syncthreads();
    const FPTYPE force2 = BlockReduce(storage).Sum(t_force2);
    if (threadIdx.x == 0)
    {
        atomicAdd(&force[ia * 3], force0);
        atomicAdd(&force[ia * 3 + 1], force1);
        atomicAdd(&force[ia * 3 + 2], force2);
    }
}

template <typename FPTYPE>
void cal_force_npw_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
    const std::complex<FPTYPE> *psiv,
    const FPTYPE *gv,
    const FPTYPE *rhocgigg_vec,
    FPTYPE *force,
    const FPTYPE *tau,
    const int npw,
    const FPTYPE omega,
    const FPTYPE tpiba,
    const int na)
{
    hipLaunchKernelGGL(
        HIP_KERNEL_NAME(cal_force_npw<FPTYPE>), na, THREADS_PER_BLOCK, 0, 0,
        reinterpret_cast<const thrust::complex<FPTYPE> *>(psiv), gv, rhocgigg_vec, force, tau, npw, omega, tpiba);

    return;
}

template struct cal_force_npw_op<double, base_device::DEVICE_GPU>;
template struct cal_force_npw_op<float, base_device::DEVICE_GPU>;

} // namespace hamilt
