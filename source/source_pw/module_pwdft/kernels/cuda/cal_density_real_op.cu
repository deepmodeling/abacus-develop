#include "source_pw/module_pwdft/kernels/cal_density_real_op.h"

#include "source_base/module_device/device_check.h"

#include <complex>
#include <thrust/complex.h>

namespace hamilt
{
template <typename Real>
__global__ void pair_density(
    const int nrxx,
    const std::size_t spin_stride,
    const thrust::complex<Real> *target,
    const thrust::complex<Real> *source,
    const std::size_t source_stride,
    const Real inv_volume,
    thrust::complex<Real> *density)
{
    const int ir = blockIdx.x * blockDim.x + threadIdx.x;
    if (ir < nrxx)
    {
        const std::size_t idx = static_cast<std::size_t>(blockIdx.y) * nrxx + ir;
        thrust::complex<Real> pair = target[idx] * thrust::conj(source[ir]);
        if (spin_stride != 0)
        {
            pair += target[idx + spin_stride] * thrust::conj(source[ir + source_stride]);
        }
        density[idx] = pair * inv_volume;
    }
}

template <typename T>
void cal_density_real_op<T, base_device::DEVICE_GPU>::operator()(
    const int count,
    const int nrxx,
    const std::size_t spin_stride,
    const T *target,
    const T *source,
    const std::size_t source_stride,
    const typename T::value_type inv_volume,
    T *density) const
{
    using Real = typename T::value_type;
    using Complex = thrust::complex<Real>;
    constexpr int threads = 256;
    const int blocks = 1 + (nrxx - 1) / threads;
    const dim3 grid(blocks, count);
    pair_density<Real><<<grid, threads>>>(
        nrxx, spin_stride, reinterpret_cast<const Complex *>(target), reinterpret_cast<const Complex *>(source),
        source_stride, inv_volume, reinterpret_cast<Complex *>(density));
    CHECK_LAST_CUDA_ERROR("pair_density");
}

template class cal_density_real_op<std::complex<float>, base_device::DEVICE_GPU>;
template class cal_density_real_op<std::complex<double>, base_device::DEVICE_GPU>;
} // namespace hamilt
