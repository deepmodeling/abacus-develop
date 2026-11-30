#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_GPU_KERNELS_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_GPU_KERNELS_H

// Private to the LaConnector sources: kernels of the gpu kind
// (la_gpu_kernels.cu for CUDA, la_gpu_kernels.hip.cu for ROCm) on whole
// column-major matrices in device memory, launched on the default stream.
// T is double or std::complex<double>.

#include "source_base/macros.h"

namespace ModuleBase
{
namespace la_gpu_kernels
{
//! A(i, i) += alpha for i < n.
template <typename T>
void add_diagonal(int n, T alpha, T* A, int lda);

//! C = diag(x) A (side 'L') or A diag(x) (side 'R') for an m x n A; x is in
//! device memory. C may be A.
template <typename T>
void scale_diagonal(char side, int m, int n, const T* A, int lda, const typename GetTypeReal<T>::type* x, T* C,
                    int ldc);

//! Overwrite the triangle opposite to uplo with the conjugate transpose of
//! the uplo triangle, so that the n x n A is Hermitian.
template <typename T>
void complete_hermitian(char uplo, int n, T* A, int lda);
} // namespace la_gpu_kernels
} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_GPU_KERNELS_H
