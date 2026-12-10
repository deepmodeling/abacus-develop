#include "source_pw/module_pwdft/kernels/cal_density_real_op.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"
#include "source_pw/module_pwdft/kernels/mul_potential_op.h"
#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include "source_base/module_device/device.h"

#include <base/macros/macros.h>
#include <hip/hip_runtime.h>
#include <hipcub/hipcub.hpp>
#include <thrust/complex.h>

namespace hamilt
{
namespace
{
constexpr int threads_per_block = 256;

template <typename Real>
__global__ void cal_density_real_kernel(const thrust::complex<Real>* psi1,
                                        const thrust::complex<Real>* psi2,
                                        thrust::complex<Real>* out,
                                        const Real omega,
                                        const int size)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size)
    {
        out[i] = psi1[i] * thrust::conj(psi2[i]) / omega;
    }
}

template <typename Real>
__global__ void mul_potential_kernel(const Real* pot, thrust::complex<Real>* density, const int size)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size)
    {
        density[i] *= pot[i];
    }
}

template <typename Real>
__global__ void vec_mul_vec_complex_kernel(const thrust::complex<Real>* a,
                                           const thrust::complex<Real>* b,
                                           thrust::complex<Real>* out,
                                           const int size)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size)
    {
        out[i] = a[i] * b[i];
    }
}

template <typename Real>
__global__ void exx_energy_kernel(const thrust::complex<Real>* density,
                                  const Real* pot,
                                  Real* result,
                                  const int size)
{
    using BlockReduce = hipcub::BlockReduce<Real, threads_per_block>;
    __shared__ typename BlockReduce::TempStorage storage;

    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const Real contribution = i < size ? thrust::norm(density[i]) * pot[i] : Real(0);
    const Real sum = BlockReduce(storage).Sum(contribution);
    if (threadIdx.x == 0)
    {
        atomicAdd(result, sum);
    }
}
} // namespace

template <typename Real>
struct cal_density_real_op<std::complex<Real>, base_device::DEVICE_GPU>
{
    using Complex = std::complex<Real>;

    void operator()(const Complex* psi1, const Complex* psi2, Complex* out, double omega, int size)
    {
        if (size == 0)
        {
            return;
        }
        const int blocks = (size + threads_per_block - 1) / threads_per_block;
        cal_density_real_kernel<<<blocks, threads_per_block>>>(
            reinterpret_cast<const thrust::complex<Real>*>(psi1),
            reinterpret_cast<const thrust::complex<Real>*>(psi2),
            reinterpret_cast<thrust::complex<Real>*>(out),
            static_cast<Real>(omega),
            size);
        const hipError_t launch_status = hipGetLastError();
        hipErrcheck(launch_status);
    }
};

template <typename Real>
struct mul_potential_op<std::complex<Real>, base_device::DEVICE_GPU>
{
    void operator()(const Real* pot, std::complex<Real>* density, int size, int, int, int)
    {
        if (size == 0)
        {
            return;
        }
        // The GPU caller passes the potential slice for this k-point pair.
        const int blocks = (size + threads_per_block - 1) / threads_per_block;
        mul_potential_kernel<<<blocks, threads_per_block>>>(pot, reinterpret_cast<thrust::complex<Real>*>(density), size);
        const hipError_t launch_status = hipGetLastError();
        hipErrcheck(launch_status);
    }
};

template <typename Real>
struct vec_mul_vec_complex_op<std::complex<Real>, base_device::DEVICE_GPU>
{
    using Complex = std::complex<Real>;

    void operator()(const Complex* a, const Complex* b, Complex* out, int size)
    {
        if (size == 0)
        {
            return;
        }
        const int blocks = (size + threads_per_block - 1) / threads_per_block;
        vec_mul_vec_complex_kernel<<<blocks, threads_per_block>>>(
            reinterpret_cast<const thrust::complex<Real>*>(a),
            reinterpret_cast<const thrust::complex<Real>*>(b),
            reinterpret_cast<thrust::complex<Real>*>(out),
            size);
        const hipError_t launch_status = hipGetLastError();
        hipErrcheck(launch_status);
    }
};

template <typename Real>
struct exx_cal_energy_op<std::complex<Real>, base_device::DEVICE_GPU>
{
    Real operator()(const std::complex<Real>* density, const Real* pot, Real scale, int size)
    {
        if (size == 0)
        {
            return Real(0);
        }
        Real* device_result = nullptr;
        hipErrcheck(hipMalloc(&device_result, sizeof(Real)));
        hipErrcheck(hipMemset(device_result, 0, sizeof(Real)));
        const int blocks = (size + threads_per_block - 1) / threads_per_block;
        exx_energy_kernel<<<blocks, threads_per_block>>>(
            reinterpret_cast<const thrust::complex<Real>*>(density), pot, device_result, size);
        const hipError_t launch_status = hipGetLastError();
        hipErrcheck(launch_status);

        Real result;
        hipErrcheck(hipMemcpy(&result, device_result, sizeof(Real), hipMemcpyDeviceToHost));
        hipErrcheck(hipFree(device_result));
        return scale * result;
    }
};

template struct cal_density_real_op<std::complex<float>, base_device::DEVICE_GPU>;
template struct cal_density_real_op<std::complex<double>, base_device::DEVICE_GPU>;
template struct mul_potential_op<std::complex<float>, base_device::DEVICE_GPU>;
template struct mul_potential_op<std::complex<double>, base_device::DEVICE_GPU>;
template struct vec_mul_vec_complex_op<std::complex<float>, base_device::DEVICE_GPU>;
template struct vec_mul_vec_complex_op<std::complex<double>, base_device::DEVICE_GPU>;
template struct exx_cal_energy_op<std::complex<float>, base_device::DEVICE_GPU>;
template struct exx_cal_energy_op<std::complex<double>, base_device::DEVICE_GPU>;
} // namespace hamilt
