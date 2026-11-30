// Kernels of the LaConnector gpu kind. This file is compiled by nvcc for CUDA
// and, through la_gpu_kernels.hip.cu, by hipcc for ROCm.

#include "source_base/module_external/la/la_gpu_kernels.h"

#include "source_base/module_device/gpu_runtime.h"

#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace ModuleBase
{
namespace la_gpu_kernels
{
namespace
{
// Device layout of std::complex<double>.
struct Complex
{
    double re;
    double im;
};

// Device type of a host scalar type.
template <typename T>
struct Device;
template <>
struct Device<double>
{
    using type = double;
};
template <>
struct Device<std::complex<double>>
{
    using type = Complex;
};

__device__ double conj_of(const double v)
{
    return v;
}
__device__ Complex conj_of(const Complex v)
{
    return Complex{v.re, -v.im};
}
__device__ double sum_of(const double a, const double b)
{
    return a + b;
}
__device__ Complex sum_of(const Complex a, const Complex b)
{
    return Complex{a.re + b.re, a.im + b.im};
}
__device__ double scaled(const double s, const double a)
{
    return s * a;
}
__device__ Complex scaled(const double s, const Complex a)
{
    return Complex{s * a.re, s * a.im};
}

template <typename D>
__global__ void add_diagonal_kernel(const int n, const D alpha, D* A, const int lda)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n)
    {
        D& a = A[static_cast<std::size_t>(i) * lda + i];
        a = sum_of(a, alpha);
    }
}

template <typename D>
__global__ void scale_kernel(const bool left, const int m, const int n, const D* A, const int lda, const double* x,
                             D* C, const int ldc)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < m && j < n)
    {
        const double s = left ? x[i] : x[j];
        C[static_cast<std::size_t>(j) * ldc + i] = scaled(s, A[static_cast<std::size_t>(j) * lda + i]);
    }
}

template <typename D>
__global__ void complete_kernel(const bool upper, const int n, D* A, const int lda)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;
    // (i, j) is in the triangle opposite to uplo: copy from (j, i).
    if (i < n && j < n && (upper ? i > j : i < j))
    {
        A[static_cast<std::size_t>(j) * lda + i] = conj_of(A[static_cast<std::size_t>(i) * lda + j]);
    }
}

void check_launch(const char* what)
{
    const gpuError_t status = gpuGetLastError();
    if (status != gpuSuccess)
    {
        throw std::runtime_error(std::string("LaConnector (gpu): ") + what + " failed: " + gpuGetErrorString(status));
    }
}

dim3 tile_grid(const int rows, const int cols, const dim3& block)
{
    return dim3((rows + block.x - 1) / block.x, (cols + block.y - 1) / block.y);
}
} // namespace

template <typename T>
void add_diagonal(const int n, const T alpha, T* A, const int lda)
{
    using D = typename Device<T>::type;
    if (n <= 0)
    {
        return;
    }
    const int threads = 256;
    add_diagonal_kernel<D><<<(n + threads - 1) / threads, threads>>>(n, *reinterpret_cast<const D*>(&alpha),
                                                                      reinterpret_cast<D*>(A), lda);
    check_launch("add_diagonal");
}

template <typename T>
void scale_diagonal(const char side, const int m, const int n, const T* A, const int lda,
                    const typename GetTypeReal<T>::type* x, T* C, const int ldc)
{
    using D = typename Device<T>::type;
    if (m <= 0 || n <= 0)
    {
        return;
    }
    const dim3 block(32, 8);
    scale_kernel<D><<<tile_grid(m, n, block), block>>>(side == 'L' || side == 'l', m, n,
                                                       reinterpret_cast<const D*>(A), lda, x,
                                                       reinterpret_cast<D*>(C), ldc);
    check_launch("scale_diagonal");
}

template <typename T>
void complete_hermitian(const char uplo, const int n, T* A, const int lda)
{
    using D = typename Device<T>::type;
    if (n <= 0)
    {
        return;
    }
    const dim3 block(32, 8);
    complete_kernel<D><<<tile_grid(n, n, block), block>>>(uplo == 'U' || uplo == 'u', n, reinterpret_cast<D*>(A), lda);
    check_launch("complete_hermitian");
}

template void add_diagonal<double>(int, double, double*, int);
template void add_diagonal<std::complex<double>>(int, std::complex<double>, std::complex<double>*, int);
template void scale_diagonal<double>(char, int, int, const double*, int, const double*, double*, int);
template void scale_diagonal<std::complex<double>>(char, int, int, const std::complex<double>*, int, const double*,
                                                   std::complex<double>*, int);
template void complete_hermitian<double>(char, int, double*, int);
template void complete_hermitian<std::complex<double>>(char, int, std::complex<double>*, int);

} // namespace la_gpu_kernels
} // namespace ModuleBase
