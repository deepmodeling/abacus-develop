#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include "source_base/module_device/device_check.h"

#include <complex>
#include <thrust/complex.h>

namespace hamilt
{
template <typename Real>
__global__ void accum_exchange(
    const int nrxx,
    const std::size_t spin_stride,
    const thrust::complex<Real> *potential,
    const thrust::complex<Real> *source,
    const Real weight,
    thrust::complex<Real> *result)
{
    const int ir = blockIdx.x * blockDim.x + threadIdx.x;
    if (ir < nrxx)
    {
        const std::size_t idx = static_cast<std::size_t>(blockIdx.y) * nrxx + ir;
        const thrust::complex<Real> value = potential[idx] * weight;
        result[idx] += source[ir] * value;
        if (spin_stride != 0)
        {
            result[idx + spin_stride] += source[ir + nrxx] * value;
        }
    }
}

template <typename T>
void exx_accum_op<T, base_device::DEVICE_GPU>::operator()(
    const int count,
    const int nrxx,
    const std::size_t spin_stride,
    const T *potential,
    const T *source,
    const typename T::value_type weight,
    T *result) const
{
    using Real = typename T::value_type;
    using Complex = thrust::complex<Real>;
    constexpr int threads = 256;
    const int blocks = 1 + (nrxx - 1) / threads;
    const dim3 grid(blocks, count);
    accum_exchange<Real><<<grid, threads>>>(
        nrxx, spin_stride, reinterpret_cast<const Complex *>(potential), reinterpret_cast<const Complex *>(source),
        weight, reinterpret_cast<Complex *>(result));
    CHECK_LAST_CUDA_ERROR("accum_exchange");
}

template <typename Real>
__global__ void accum_pairs(
    const int count,
    const int grid,
    const std::size_t spin_stride,
    const int start,
    const int source,
    const Real *weights,
    const thrust::complex<Real> *potential,
    const thrust::complex<Real> *states,
    thrust::complex<Real> *images)
{
    using T = thrust::complex<Real>;
    const int ir = blockIdx.x * blockDim.x + threadIdx.x;
    if (ir < grid)
    {
        const std::size_t src = static_cast<std::size_t>(source) * grid + ir;
        T reverse = 0;
        T reverse_down = 0;
        for (int ib = 0; ib < count; ++ib)
        {
            const int i = start + ib;
            const std::size_t dst = static_cast<std::size_t>(i) * grid + ir;
            const T v = potential[static_cast<std::size_t>(ib) * grid + ir];
            const T forward = weights[source] * v;
            images[dst] += states[src] * forward;
            if (spin_stride != 0)
            {
                images[dst + spin_stride] += states[src + spin_stride] * forward;
            }
            if (i != source && weights[i] != 0)
            {
                const T back = weights[i] * thrust::conj(v);
                reverse += states[dst] * back;
                if (spin_stride != 0)
                {
                    reverse_down += states[dst + spin_stride] * back;
                }
            }
        }
        images[src] += reverse;
        if (spin_stride != 0)
        {
            images[src + spin_stride] += reverse_down;
        }
    }
}

template <typename T>
void exx_accum_op<T, base_device::DEVICE_GPU>::add_pairs(
    const int count,
    const int grid,
    const std::size_t spin_stride,
    const int start,
    const int source,
    const typename T::value_type *weights,
    const T *potential,
    const T *states,
    T *images) const
{
    using Real = typename T::value_type;
    using Complex = thrust::complex<Real>;
    constexpr int threads = 256;
    const int blocks = 1 + (grid - 1) / threads;
    accum_pairs<Real><<<blocks, threads>>>(
        count, grid, spin_stride, start, source, weights, reinterpret_cast<const Complex *>(potential),
        reinterpret_cast<const Complex *>(states), reinterpret_cast<Complex *>(images));
    CHECK_LAST_CUDA_ERROR("accum_pairs");
}

template class exx_accum_op<std::complex<float>, base_device::DEVICE_GPU>;
template class exx_accum_op<std::complex<double>, base_device::DEVICE_GPU>;
} // namespace hamilt
