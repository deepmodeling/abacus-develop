#include "source_base/module_device/device_check.h"
#include "source_pw/module_rt/kernels/pt_op.h"

#include <complex>
#include <cstdint>
#include <thrust/complex.h>

namespace hsolver
{
namespace
{
constexpr int block_size = 256;

template <typename Real>
__global__ void shifted_kernel(
    int ld,
    int dim,
    const int *initial_col_idx,
    const double *shifts,
    thrust::complex<Real> coeff,
    const thrust::complex<Real> *x,
    const thrust::complex<Real> *rhs,
    thrust::complex<Real> *hx)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y;
    if (i < dim)
    {
        const int a = initial_col_idx ? initial_col_idx[j] : j;
        const Real shift = static_cast<Real>(shifts[a]);
        const int64_t k = static_cast<int64_t>(j) * ld + i;
        const thrust::complex<Real> lhs = x[k] + coeff * (hx[k] - shift * x[k]);
        hx[k] = rhs ? rhs[k] - lhs : lhs;
    }
}

template <typename Real>
__global__ void kinetic_kernel(
    int ld,
    int dim,
    const int *initial_col_idx,
    const double *shifts,
    thrust::complex<Real> coeff,
    const double *energy,
    const thrust::complex<Real> *residual,
    const thrust::complex<Real> *coarse,
    thrust::complex<Real> *y)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y;
    if (i < dim)
    {
        using C = thrust::complex<Real>;
        const int a = initial_col_idx ? initial_col_idx[j] : j;
        const Real shift = static_cast<Real>(shifts[a]);
        const int64_t k = static_cast<int64_t>(j) * ld + i;
        const C diagonal = C(1) + coeff * (static_cast<Real>(energy[i]) - shift);
        const C correction = coarse ? coarse[k] : C(0);
        y[k] = correction + residual[k] / diagonal;
    }
}
} // namespace

template <typename T>
void pt_op<T, base_device::DEVICE_GPU>::shifted(
    int ld,
    int dim,
    int cols,
    const int *initial_col_idx,
    const double *shifts,
    T coeff,
    const T *x,
    const T *rhs,
    T *hx) const
{
    if (dim == 0 || cols == 0)
    {
        return;
    }
    using C = thrust::complex<typename T::value_type>;
    const dim3 grid((dim + block_size - 1) / block_size, cols);
    const C factor(coeff.real(), coeff.imag());
    shifted_kernel<<<grid, block_size>>>(
        ld, dim, initial_col_idx, shifts, factor, reinterpret_cast<const C *>(x), reinterpret_cast<const C *>(rhs),
        reinterpret_cast<C *>(hx));
    CHECK_LAST_CUDA_ERROR("shifted_kernel");
}

template <typename T>
void pt_op<T, base_device::DEVICE_GPU>::kinetic(
    int ld,
    int dim,
    int cols,
    const int *initial_col_idx,
    const double *shifts,
    T coeff,
    const double *energy,
    const T *residual,
    const T *coarse,
    T *y) const
{
    if (dim == 0 || cols == 0)
    {
        return;
    }
    using C = thrust::complex<typename T::value_type>;
    const dim3 grid((dim + block_size - 1) / block_size, cols);
    const C factor(coeff.real(), coeff.imag());
    kinetic_kernel<<<grid, block_size>>>(
        ld, dim, initial_col_idx, shifts, factor, energy, reinterpret_cast<const C *>(residual),
        reinterpret_cast<const C *>(coarse), reinterpret_cast<C *>(y));
    CHECK_LAST_CUDA_ERROR("kinetic_kernel");
}

template class pt_op<std::complex<float>, base_device::DEVICE_GPU>;
template class pt_op<std::complex<double>, base_device::DEVICE_GPU>;
} // namespace hsolver
