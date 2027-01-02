#include "source_pw/module_pwdft/kernels/force_op.h"

#include "source_base/constants.h"

#include <complex>
#include <cstddef>

#include <base/macros/macros.h>
#include <hip/hip_runtime.h>
#include <hipcub/hipcub.hpp>
#include <thrust/complex.h>

#define THREADS_PER_BLOCK 256

namespace hamilt
{

template <typename FPTYPE>
__device__ void store_force(const int iat,
                            const FPTYPE scale,
                            const FPTYPE force_x,
                            const FPTYPE force_y,
                            const FPTYPE force_z,
                            FPTYPE* force)
{
    using BlockReduce = hipcub::BlockReduce<FPTYPE, THREADS_PER_BLOCK>;
    __shared__ typename BlockReduce::TempStorage storage_x;
    __shared__ typename BlockReduce::TempStorage storage_y;
    __shared__ typename BlockReduce::TempStorage storage_z;

    const FPTYPE sum_x = BlockReduce(storage_x).Sum(force_x);
    const FPTYPE sum_y = BlockReduce(storage_y).Sum(force_y);
    const FPTYPE sum_z = BlockReduce(storage_z).Sum(force_z);
    if (threadIdx.x == 0)
    {
        force[iat * 3] = scale * sum_x;
        force[iat * 3 + 1] = scale * sum_y;
        force[iat * 3 + 2] = scale * sum_z;
    }
}

template <typename FPTYPE>
__global__ void force_loc_kernel(
    const int npw,
    const FPTYPE tpiba_omega,
    const int *iat2it,
    const int *ig2gg_d,
    const FPTYPE *gcar_d,
    const FPTYPE *tau_d,
    const thrust::complex<FPTYPE> *aux_d,
    const FPTYPE *vloc_d,
    const int vloc_nc,
    FPTYPE *forcelc_d)
{
    const int iat = blockIdx.x;
    const int tid = threadIdx.x;
    const int it = iat2it[iat]; // get the type of atom

    // Initialize force components
    FPTYPE force_x = 0.0;
    FPTYPE force_y = 0.0;
    FPTYPE force_z = 0.0;

    const FPTYPE tau_x = tau_d[iat * 3 + 0];
    const FPTYPE tau_y = tau_d[iat * 3 + 1];
    const FPTYPE tau_z = tau_d[iat * 3 + 2];

    // Process all plane waves in chunks of blockDim.x
    for (int ig = tid; ig < npw; ig += blockDim.x)
    {
        const FPTYPE gcar_x = gcar_d[ig * 3 + 0];
        const FPTYPE gcar_y = gcar_d[ig * 3 + 1];
        const FPTYPE gcar_z = gcar_d[ig * 3 + 2];

        // Calculate phase factor
        const FPTYPE phase = ModuleBase::TWO_PI * (gcar_x * tau_x + gcar_y * tau_y + gcar_z * tau_z);
        const FPTYPE sinp = std::sin(phase);
        const FPTYPE cosp = std::cos(phase);

        // Get vloc value
        const FPTYPE vloc_val = vloc_d[it * vloc_nc + ig2gg_d[ig]];

        // Calculate factor
        const thrust::complex<FPTYPE> aux_val = aux_d[ig];
        const FPTYPE factor = vloc_val * (cosp * aux_val.imag() + sinp * aux_val.real());

        // Multiply by gcar components
        force_x += gcar_x * factor;
        force_y += gcar_y * factor;
        force_z += gcar_z * factor;
    }

    store_force(iat, tpiba_omega, force_x, force_y, force_z, forcelc_d);
}

template <typename FPTYPE>
__global__ void force_ew_kernel(
    const int npw,
    const int ig_gge0,
    const int *iat2it,
    const FPTYPE *gcar_d,
    const FPTYPE *tau_d,
    const FPTYPE *it_fact_d,
    const thrust::complex<FPTYPE> *aux_d,
    FPTYPE *forceion_d)
{
    const int iat = blockIdx.x;
    const int tid = threadIdx.x;
    const int it = iat2it[iat];               // get the type of atom
    const FPTYPE it_fact_val = it_fact_d[it]; // Get it_fact value

    // Initialize force components
    FPTYPE force_x = 0.0;
    FPTYPE force_y = 0.0;
    FPTYPE force_z = 0.0;

    const FPTYPE tau_x = tau_d[iat * 3 + 0];
    const FPTYPE tau_y = tau_d[iat * 3 + 1];
    const FPTYPE tau_z = tau_d[iat * 3 + 2];

    for (int ig = tid; ig < npw; ig += blockDim.x)
    {
        if (ig == ig_gge0)
        {
            continue;
        }
        const FPTYPE gcar_x = gcar_d[ig * 3 + 0];
        const FPTYPE gcar_y = gcar_d[ig * 3 + 1];
        const FPTYPE gcar_z = gcar_d[ig * 3 + 2];

        // Calculate phase factor
        const FPTYPE phase = ModuleBase::TWO_PI * (gcar_x * tau_x + gcar_y * tau_y + gcar_z * tau_z);
        const FPTYPE sinp = std::sin(phase);
        const FPTYPE cosp = std::cos(phase);

        // Calculate force contribution
        const FPTYPE sumnb = -cosp * aux_d[ig].imag() + sinp * aux_d[ig].real();

        // Multiply by gcar components
        force_x += gcar_x * sumnb;
        force_y += gcar_y * sumnb;
        force_z += gcar_z * sumnb;
    }

    store_force(iat, it_fact_val, force_x, force_y, force_z, forceion_d);
}

template <typename FPTYPE>
void cal_force_loc_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
    const int nat,
    const int npw,
    const FPTYPE tpiba_omega,
    const int *iat2it,
    const int *ig2igg,
    const FPTYPE *gcar,
    const FPTYPE *tau,
    const std::complex<FPTYPE> *aux,
    const FPTYPE *vloc,
    const int vloc_nc,
    FPTYPE *forcelc)
{
    if (nat == 0)
    {
        return;
    }
    force_loc_kernel<FPTYPE><<<nat, THREADS_PER_BLOCK>>>(
        npw, tpiba_omega, iat2it, ig2igg, gcar, tau, reinterpret_cast<const thrust::complex<FPTYPE> *>(aux), vloc,
        vloc_nc,
        forcelc);
    hipCheckOnDebug();
}

template <typename FPTYPE>
void cal_force_ew_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
    const int nat,
    const int npw,
    const int ig_gge0,
    const int *iat2it,
    const FPTYPE *gcar,
    const FPTYPE *tau,
    const FPTYPE *it_fact,
    const std::complex<FPTYPE> *aux,
    FPTYPE *forceion)
{
    if (nat == 0)
    {
        return;
    }
    force_ew_kernel<FPTYPE><<<nat, THREADS_PER_BLOCK>>>(
        npw, ig_gge0, iat2it, gcar, tau, it_fact, reinterpret_cast<const thrust::complex<FPTYPE> *>(aux),
        forceion);
    hipCheckOnDebug();
}

template struct cal_force_loc_op<float, base_device::DEVICE_GPU>;
template struct cal_force_loc_op<double, base_device::DEVICE_GPU>;
template struct cal_force_ew_op<float, base_device::DEVICE_GPU>;
template struct cal_force_ew_op<double, base_device::DEVICE_GPU>;

} // namespace hamilt
