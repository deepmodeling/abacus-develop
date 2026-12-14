#include "source_pw/module_pwdft/kernels/mul_potential_op.h"

#include "source_base/module_device/device_check.h"

#include <complex>
#include <cstddef>
#include <thrust/complex.h>

namespace hamilt
{
template <typename Real>
__global__ void mul_potential_kernel(const int size, const Real *pot, thrust::complex<Real> *rho)
{
    const int ig = blockIdx.x * blockDim.x + threadIdx.x;
    if (ig < size)
    {
        rho[static_cast<std::size_t>(blockIdx.y) * size + ig] *= pot[ig];
    }
}

template <typename T>
void mul_potential_op<T, base_device::DEVICE_GPU>::operator()(
    const int count,
    const int size,
    const typename T::value_type *pot,
    T *rho) const
{
    using Complex = thrust::complex<typename T::value_type>;
    constexpr int threads = 256;
    const int blocks = 1 + (size - 1) / threads;
    const dim3 grid(blocks, count);
    mul_potential_kernel<<<grid, threads>>>(size, pot, reinterpret_cast<Complex *>(rho));
    CHECK_LAST_CUDA_ERROR("mul_potential_kernel");
}

template class mul_potential_op<std::complex<float>, base_device::DEVICE_GPU>;
template class mul_potential_op<std::complex<double>, base_device::DEVICE_GPU>;
} // namespace hamilt
