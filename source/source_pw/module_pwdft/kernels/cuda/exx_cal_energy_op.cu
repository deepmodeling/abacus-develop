#include "source_base/module_device/device_check.h"
#include "source_base/module_device/kernel_compat.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <cstddef>
#ifdef __HIPCC__
#include <hipcub/hipcub.hpp>
#else
#include <cub/block/block_reduce.cuh>
#endif
#include <thrust/complex.h>

namespace hamilt
{
namespace
{
constexpr int block_size = 256;

template <typename Real>
__global__ void sum_pair_energy(
    const int npw,
    const int stride,
    const int *map,
    const thrust::complex<Real> *density,
    const Real *pot,
    const double weight,
    double *energy)
{
    const int ib = blockIdx.y;
    const thrust::complex<Real> *rho = density + static_cast<std::size_t>(ib) * stride;
    double sum = 0.0;
    for (int ig = blockIdx.x * blockDim.x + threadIdx.x; ig < npw; ig += blockDim.x * gridDim.x)
    {
        const int index = map == nullptr ? ig : map[ig];
        const double re = rho[index].real();
        const double im = rho[index].imag();
        sum += (re * re + im * im) * pot[ig];
    }
#ifdef __HIPCC__
    using Reduce = hipcub::BlockReduce<double, block_size>;
#else
    using Reduce = cub::BlockReduce<double, block_size>;
#endif
    __shared__ typename Reduce::TempStorage storage;
    const double partial = Reduce(storage).Sum(sum);
    if (threadIdx.x == 0)
    {
        atomicAdd(energy + ib, weight * partial);
    }
}
} // namespace

template <typename Real>
void exx_cal_energy_op<Real, base_device::DEVICE_GPU>::operator()(
    const int nbands,
    const int npw,
    const int stride,
    const int *map,
    const std::complex<Real> *density,
    const Real *pot,
    const double weight,
    double *energy) const
{
    // Each block handles up to four G vectors per thread before the reduction.
    constexpr int tile = 4 * block_size;
    const dim3 grid(1 + (npw - 1) / tile, nbands);
    sum_pair_energy<<<grid, block_size>>>(
        npw, stride, map, reinterpret_cast<const thrust::complex<Real> *>(density), pot, weight, energy);
    CHECK_LAST_CUDA_ERROR("sum_pair_energy");
}

template class exx_cal_energy_op<float, base_device::DEVICE_GPU>;
template class exx_cal_energy_op<double, base_device::DEVICE_GPU>;
} // namespace hamilt
