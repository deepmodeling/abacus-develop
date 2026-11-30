#ifndef BASE_THIRD_PARTY_CUBLAS_H_
#define BASE_THIRD_PARTY_CUBLAS_H_

#include <cstdint>

#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <base/macros/cuda.h>

namespace container {
namespace cuBlasConnector {

static inline
void trsm(cublasHandle_t& handle, const char uplo, const char diag, const int n,
          const float* matrix, const int lda, float* inverse)
{
    const float one = 1.0f;
    const cublasFillMode_t triangle = cublas_fill_mode(uplo);
    const cublasDiagType_t diagonal = cublas_diag_type(diag);
    CHECK_CUBLAS(cublasStrsm(handle, CUBLAS_SIDE_LEFT, triangle, CUBLAS_OP_N, diagonal, n, n, &one, matrix, lda, inverse, n));
}

static inline
void trsm(cublasHandle_t& handle, const char uplo, const char diag, const int n,
          const double* matrix, const int lda, double* inverse)
{
    const double one = 1.0;
    const cublasFillMode_t triangle = cublas_fill_mode(uplo);
    const cublasDiagType_t diagonal = cublas_diag_type(diag);
    CHECK_CUBLAS(cublasDtrsm(handle, CUBLAS_SIDE_LEFT, triangle, CUBLAS_OP_N, diagonal, n, n, &one, matrix, lda, inverse, n));
}

static inline
void trsm(cublasHandle_t& handle, const char uplo, const char diag, const int n,
          const std::complex<float>* matrix, const int lda, std::complex<float>* inverse)
{
    const cuComplex one = make_cuComplex(1.0f, 0.0f);
    const cublasFillMode_t triangle = cublas_fill_mode(uplo);
    const cublasDiagType_t diagonal = cublas_diag_type(diag);
    const cuComplex* cuda_matrix = reinterpret_cast<const cuComplex*>(matrix);
    cuComplex* cuda_inverse = reinterpret_cast<cuComplex*>(inverse);
    CHECK_CUBLAS(cublasCtrsm(handle, CUBLAS_SIDE_LEFT, triangle, CUBLAS_OP_N, diagonal, n, n, &one, cuda_matrix, lda, cuda_inverse, n));
}

static inline
void trsm(cublasHandle_t& handle, const char uplo, const char diag, const int n,
          const std::complex<double>* matrix, const int lda, std::complex<double>* inverse)
{
    const cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    const cublasFillMode_t triangle = cublas_fill_mode(uplo);
    const cublasDiagType_t diagonal = cublas_diag_type(diag);
    const cuDoubleComplex* cuda_matrix = reinterpret_cast<const cuDoubleComplex*>(matrix);
    cuDoubleComplex* cuda_inverse = reinterpret_cast<cuDoubleComplex*>(inverse);
    CHECK_CUBLAS(cublasZtrsm(handle, CUBLAS_SIDE_LEFT, triangle, CUBLAS_OP_N, diagonal, n, n, &one, cuda_matrix, lda, cuda_inverse, n));
}

static inline
void copy(cublasHandle_t& handle, const int& n, const float *x, const int& incx, float *y, const int& incy)
{
    CHECK_CUBLAS(cublasScopy(handle, n, x, incx, y, incy));
}
static inline
void copy(cublasHandle_t& handle, const int& n, const double *x, const int& incx, double *y, const int& incy)
{
    CHECK_CUBLAS(cublasDcopy(handle, n, x, incx, y, incy));
}
static inline
void copy(cublasHandle_t& handle, const int& n, const std::complex<float> *x, const int& incx, std::complex<float> *y, const int& incy)
{
    CHECK_CUBLAS(cublasCcopy(handle, n, reinterpret_cast<const cuComplex*>(x), incx, reinterpret_cast<cuComplex*>(y), incy));
}
static inline
void copy(cublasHandle_t& handle, const int& n, const std::complex<double> *x, const int& incx, std::complex<double> *y, const int& incy)
{
    CHECK_CUBLAS(cublasZcopy(handle, n, reinterpret_cast<const cuDoubleComplex*>(x), incx, reinterpret_cast<cuDoubleComplex*>(y), incy));
}

static inline
void nrm2(cublasHandle_t& handle, const int& n, const float *x, const int& incx, float* result)
{
    CHECK_CUBLAS(cublasSnrm2(handle, n, x, incx, result));
}
static inline
void nrm2(cublasHandle_t& handle, const int& n, const double *x, const int& incx, double* result)
{
    CHECK_CUBLAS(cublasDnrm2(handle, n, x, incx, result));
}
static inline
void nrm2(cublasHandle_t& handle, const int& n, const std::complex<float> *x, const int& incx, float* result)
{
    CHECK_CUBLAS(cublasScnrm2(handle, n, reinterpret_cast<const cuComplex*>(x), incx, result));
}
static inline
void nrm2(cublasHandle_t& handle, const int& n, const std::complex<double> *x, const int& incx, double* result)
{
    CHECK_CUBLAS(cublasDznrm2(handle, n, reinterpret_cast<const cuDoubleComplex*>(x), incx, result));
}

static inline
void dot(cublasHandle_t& handle, const int& n, const float *x, const int& incx, const float *y, const int& incy, float* result)
{
    CHECK_CUBLAS(cublasSdot(handle, n, x, incx, y, incy, result));
}
static inline
void dot(cublasHandle_t& handle, const int& n, const double *x, const int& incx, const double *y, const int& incy, double* result)
{
    CHECK_CUBLAS(cublasDdot(handle, n, x, incx, y, incy, result));
}
static inline
void dot(cublasHandle_t& handle, const int& n, const std::complex<float> *x, const int& incx, const std::complex<float> *y, const int& incy, cuComplex* result)
{
    CHECK_CUBLAS(cublasCdotc(handle, n, reinterpret_cast<const cuComplex*>(x), incx, reinterpret_cast<const cuComplex*>(y), incy, result));
}
static inline
void dot(cublasHandle_t& handle, const int& n, const std::complex<double> *x, const int& incx, const std::complex<double> *y, const int& incy, cuDoubleComplex* result)
{
    CHECK_CUBLAS(cublasZdotc(handle, n, reinterpret_cast<const cuDoubleComplex*>(x), incx, reinterpret_cast<const cuDoubleComplex*>(y), incy, result));
}

static inline
void axpy(cublasHandle_t& handle, const int& n, const float& alpha, const float *x, const int& incx, float *y, const int& incy)
{
    CHECK_CUBLAS(cublasSaxpy(handle, n, &alpha, x, incx, y, incy));
}
static inline
void axpy(cublasHandle_t& handle, const int& n, const double& alpha, const double *x, const int& incx, double *y, const int& incy)
{
    CHECK_CUBLAS(cublasDaxpy(handle, n, &alpha, x, incx, y, incy));
}
static inline
void axpy(cublasHandle_t& handle, const int& n, const std::complex<float>& alpha, const std::complex<float> *x, const int& incx, std::complex<float> *y, const int& incy)
{
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    CHECK_CUBLAS(cublasCaxpy(handle, n, &alpha_cu, reinterpret_cast<const cuComplex*>(x), incx, reinterpret_cast<cuComplex*>(y), incy));
}
static inline
void axpy(cublasHandle_t& handle, const int& n, const std::complex<double>& alpha, const std::complex<double> *x, const int& incx, std::complex<double> *y, const int& incy)
{
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    CHECK_CUBLAS(cublasZaxpy(handle, n, &alpha_cu, reinterpret_cast<const cuDoubleComplex*>(x), incx, reinterpret_cast<cuDoubleComplex*>(y), incy));
}

static inline
void scal(cublasHandle_t& handle, const int& n,  const float& alpha, float *x, const int& incx)
{
    CHECK_CUBLAS(cublasSscal(handle, n, &alpha, x, incx));
}
static inline
void scal(cublasHandle_t& handle, const int& n, const double& alpha, double *x, const int& incx)
{
    CHECK_CUBLAS(cublasDscal(handle, n, &alpha, x, incx));
}
static inline
void scal(cublasHandle_t& handle, const int& n, const std::complex<float>& alpha, std::complex<float> *x, const int& incx)
{
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    CHECK_CUBLAS(cublasCscal(handle, n, &alpha_cu, reinterpret_cast<cuComplex*>(x), incx));
}
static inline
void scal(cublasHandle_t& handle, const int& n, const std::complex<double>& alpha, std::complex<double> *x, const int& incx)
{
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    CHECK_CUBLAS(cublasZscal(handle, n, &alpha_cu, reinterpret_cast<cuDoubleComplex*>(x), incx));
}

static inline
void gemv(cublasHandle_t& handle, const char& trans, const int& m, const int& n,
          const float& alpha, const float *A, const int& lda, const float *x, const int& incx,
          const float& beta, float *y, const int& incy)
{
   CHECK_CUBLAS(cublasSgemv(handle, GetCublasOperation(trans, false), m, n, &alpha, A, lda, x, incx, &beta, y, incy));
}
static inline
void gemv(cublasHandle_t& handle, const char& trans, const int& m, const int& n,
          const double& alpha, const double *A, const int& lda, const double *x, const int& incx,
          const double& beta, double *y, const int& incy)
{
    CHECK_CUBLAS(cublasDgemv(handle, GetCublasOperation(trans, false), m, n, &alpha, A, lda, x, incx, &beta, y, incy));
}
static inline
void gemv(cublasHandle_t& handle, const char& trans, const int& m, const int& n,
          const std::complex<float>& alpha, const std::complex<float> *A, const int& lda, const std::complex<float> *x, const int& incx,
          const std::complex<float>& beta, std::complex<float> *y, const int& incy)
{
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    const cuComplex beta_cu = make_cuComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasCgemv(handle, GetCublasOperation(trans), m, n, &alpha_cu,
        reinterpret_cast<const cuComplex*>(A), lda, reinterpret_cast<const cuComplex*>(x), incx, &beta_cu, reinterpret_cast<cuComplex*>(y), incy));
}
static inline
void gemv(cublasHandle_t& handle, const char& trans, const int& m, const int& n,
          const std::complex<double>& alpha, const std::complex<double> *A, const int& lda, const std::complex<double> *x, const int& incx,
          const std::complex<double>& beta, std::complex<double> *y, const int& incy)
{
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasZgemv(handle, GetCublasOperation(trans), m, n, &alpha_cu,
        reinterpret_cast<const cuDoubleComplex*>(A), lda, reinterpret_cast<const cuDoubleComplex*>(x), incx, &beta_cu, reinterpret_cast<cuDoubleComplex*>(y), incy));
}

template <typename T>
static inline
void gemv_batched(cublasHandle_t& handle, const char& trans, const int& m, const int& n,
          const T& alpha, T** A, const int& lda, T** x, const int& incx,
          const T& beta, T** y, const int& incy, const int& batch_size)
{
    for (int ii = 0; ii < batch_size; ++ii) {
        // Call the single GEMV for each pair of matrix A[ii] and vector x[ii]
        cuBlasConnector::gemv(handle, trans, m, n, alpha, A[ii], lda, x[ii], incx, beta, y[ii], incy);
    }
}

template <typename T>
static inline
void gemv_batched_strided(cublasHandle_t& handle, const char& transa, const int& m, const int& n,
          const T& alpha, const T* A, const int& lda, const int64_t& stride_a, const T* x, const int& incx, const int64_t& stride_x,
          const T& beta, T* y, const int& incy, const int64_t& stride_y, const int& batch_size)
{
    for (int ii = 0; ii < batch_size; ii++) {
        // Call the single GEMV for each pair of matrix A[ii] and vector x[ii]
        cuBlasConnector::gemv(handle, transa, m, n, alpha, A + ii * stride_a, lda, x + ii * stride_x, incx, beta, y + ii * stride_y, incy);
    }
}

static inline
void gemm(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const float& alpha, const float* A, const int& lda, const float* B, const int& ldb,
          const float& beta, float* C, const int& ldc)
{
    CHECK_CUBLAS(cublasSgemm(handle, GetCublasOperation(transa, false), GetCublasOperation(transb, false),
                m, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc));
}
static inline
void gemm(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const double& alpha, const double* A, const int& lda, const double* B, const int& ldb,
          const double& beta, double* C, const int& ldc)
{
    CHECK_CUBLAS(cublasDgemm(handle, GetCublasOperation(transa, false), GetCublasOperation(transb, false),
                m, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc));
}
static inline
void gemm(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<float>& alpha, const std::complex<float>* A, const int& lda, const std::complex<float>* B, const int& ldb,
          const std::complex<float>& beta, std::complex<float>* C, const int& ldc)
{
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    const cuComplex beta_cu = make_cuComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasCgemm(handle, GetCublasOperation(transa), GetCublasOperation(transb),
                m, n, k,
                &alpha_cu,
                reinterpret_cast<const cuComplex*>(A), lda,
                reinterpret_cast<const cuComplex*>(B), ldb,
                &beta_cu,
                reinterpret_cast<cuComplex*>(C), ldc));
}
static inline
void gemm(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<double>& alpha, const std::complex<double>* A, const int& lda, const std::complex<double>* B, const int& ldb,
          const std::complex<double>& beta, std::complex<double>* C, const int& ldc)
{
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasZgemm(handle, GetCublasOperation(transa), GetCublasOperation(transb),
                m, n, k,
                &alpha_cu,
                reinterpret_cast<const cuDoubleComplex*>(A), lda,
                reinterpret_cast<const cuDoubleComplex*>(B), ldb,
                &beta_cu,
                reinterpret_cast<cuDoubleComplex*>(C), ldc));
}

template <typename T>
static inline
T** allocate_(T** in, const int& batch_size)
{
    T** out = nullptr;
    CHECK_CUDA(cudaMalloc(reinterpret_cast<void **>(&out), sizeof(T*) * batch_size));
    CHECK_CUDA(cudaMemcpy(out, in, sizeof(T*) * batch_size, cudaMemcpyHostToDevice));
    return out;
}

static inline
void gemm_batched(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const float& alpha, float** A, const int& lda, float** B, const int& ldb,
          const float& beta, float** C, const int& ldc, const int& batch_size)
{
    const cublasOperation_t op_a = GetCublasOperation(transa, false);
    const cublasOperation_t op_b = GetCublasOperation(transb, false);
    float** d_A = allocate_(A, batch_size);
    float** d_B = allocate_(B, batch_size);
    float** d_C = allocate_(C, batch_size);
    CHECK_CUBLAS(cublasSgemmBatched(handle, op_a, op_b,
                       m, n, k, &alpha, d_A, lda, d_B, ldb, &beta, d_C, ldc, batch_size));
    CHECK_CUDA(cudaFree(d_A));
    CHECK_CUDA(cudaFree(d_B));
    CHECK_CUDA(cudaFree(d_C));
}
static inline
void gemm_batched(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const double& alpha, double** A, const int& lda, double** B, const int& ldb,
          const double& beta, double** C, const int& ldc, const int& batch_size)
{
    const cublasOperation_t op_a = GetCublasOperation(transa, false);
    const cublasOperation_t op_b = GetCublasOperation(transb, false);
    double** d_A = allocate_(A, batch_size);
    double** d_B = allocate_(B, batch_size);
    double** d_C = allocate_(C, batch_size);
    CHECK_CUBLAS(cublasDgemmBatched(handle, op_a, op_b,
                       m, n, k, &alpha, d_A, lda, d_B, ldb, &beta, d_C, ldc, batch_size));
    CHECK_CUDA(cudaFree(d_A));
    CHECK_CUDA(cudaFree(d_B));
    CHECK_CUDA(cudaFree(d_C));
}
static inline
void gemm_batched(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<float>& alpha, std::complex<float>** A, const int& lda, std::complex<float>** B, const int& ldb,
          const std::complex<float>& beta, std::complex<float>** C, const int& ldc, const int& batch_size)
{
    const cublasOperation_t op_a = GetCublasOperation(transa);
    const cublasOperation_t op_b = GetCublasOperation(transb);
    std::complex<float>** d_A = allocate_(A, batch_size);
    std::complex<float>** d_B = allocate_(B, batch_size);
    std::complex<float>** d_C = allocate_(C, batch_size);
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    const cuComplex beta_cu = make_cuComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasCgemmBatched(handle, op_a, op_b,
                       m, n, k,
                       &alpha_cu,
                       reinterpret_cast<cuComplex**>(d_A), lda,
                       reinterpret_cast<cuComplex**>(d_B), ldb,
                       &beta_cu,
                       reinterpret_cast<cuComplex**>(d_C), ldc, batch_size));
    CHECK_CUDA(cudaFree(d_A));
    CHECK_CUDA(cudaFree(d_B));
    CHECK_CUDA(cudaFree(d_C));
}
static inline
void gemm_batched(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<double>& alpha, std::complex<double>** A, const int& lda, std::complex<double>** B, const int& ldb,
          const std::complex<double>& beta, std::complex<double>** C, const int& ldc, const int& batch_size)
{
    const cublasOperation_t op_a = GetCublasOperation(transa);
    const cublasOperation_t op_b = GetCublasOperation(transb);
    std::complex<double>** d_A = allocate_(A, batch_size);
    std::complex<double>** d_B = allocate_(B, batch_size);
    std::complex<double>** d_C = allocate_(C, batch_size);
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasZgemmBatched(handle, op_a, op_b,
                       m, n, k,
                       &alpha_cu,
                       reinterpret_cast<cuDoubleComplex**>(d_A), lda,
                       reinterpret_cast<cuDoubleComplex**>(d_B), ldb,
                       &beta_cu,
                       reinterpret_cast<cuDoubleComplex**>(d_C), ldc, batch_size));
    CHECK_CUDA(cudaFree(d_A));
    CHECK_CUDA(cudaFree(d_B));
    CHECK_CUDA(cudaFree(d_C));
}

static inline
void gemm_batched_strided(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const float& alpha, const float* A, const int& lda, const int& stride_a, const float* B, const int& ldb, const int& stride_b,
          const float& beta, float* C, const int& ldc, const int& stride_c, const int& batch_size)
{
    CHECK_CUBLAS(cublasSgemmStridedBatched(
            handle,
            GetCublasOperation(transa, false),
            GetCublasOperation(transb, false),
            m, n, k,
            &alpha,
            A, lda, stride_a,
            B, ldb, stride_b,
            &beta,
            C, ldc, stride_c,
            batch_size));
}
static inline
void gemm_batched_strided(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const double& alpha, const double* A, const int& lda, const int& stride_a, const double* B, const int& ldb, const int& stride_b,
          const double& beta, double* C, const int& ldc, const int& stride_c, const int& batch_size)
{
    CHECK_CUBLAS(cublasDgemmStridedBatched(
            handle,
            GetCublasOperation(transa, false),
            GetCublasOperation(transb, false),
            m, n, k,
            &alpha,
            A, lda, stride_a,
            B, ldb, stride_b,
            &beta,
            C, ldc, stride_c,
            batch_size));
}
static inline
void gemm_batched_strided(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<float>& alpha, const std::complex<float>* A, const int& lda, const int& stride_a, const std::complex<float>* B, const int& ldb, const int& stride_b,
          const std::complex<float>& beta, std::complex<float>* C, const int& ldc, const int& stride_c, const int& batch_size)
{
    const cuComplex alpha_cu = make_cuComplex(alpha.real(), alpha.imag());
    const cuComplex beta_cu = make_cuComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasCgemmStridedBatched(
            handle,
            GetCublasOperation(transa),
            GetCublasOperation(transb),
            m, n, k,
            &alpha_cu,
            reinterpret_cast<const cuComplex*>(A), lda, stride_a,
            reinterpret_cast<const cuComplex*>(B), ldb, stride_b,
            &beta_cu,
            reinterpret_cast<cuComplex*>(C), ldc, stride_c,
            batch_size));
}
static inline
void gemm_batched_strided(cublasHandle_t& handle, const char& transa, const char& transb, const int& m, const int& n, const int& k,
          const std::complex<double>& alpha, const std::complex<double>* A, const int& lda, const int& stride_a, const std::complex<double>* B, const int& ldb, const int& stride_b,
          const std::complex<double>& beta, std::complex<double>* C, const int& ldc, const int& stride_c, const int& batch_size)
{
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta.real(), beta.imag());
    CHECK_CUBLAS(cublasZgemmStridedBatched(
            handle,
            GetCublasOperation(transa),
            GetCublasOperation(transb),
            m, n, k,
            &alpha_cu,
            reinterpret_cast<const cuDoubleComplex*>(A), lda, stride_a,
            reinterpret_cast<const cuDoubleComplex*>(B), ldb, stride_b,
            &beta_cu,
            reinterpret_cast<cuDoubleComplex*>(C), ldc, stride_c,
            batch_size));
}


// ---- General forms (double, complex<double>), used by the LaConnector gpu kind ----
// The caller checks the option letters.

static inline cublasSideMode_t cublas_side_mode(const char side)
{
    return (side == 'L' || side == 'l') ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT;
}

//! C = alpha * op(A) + beta * C, in place.
static inline
void geam(cublasHandle_t& handle, const char transa, const int m, const int n, const double& alpha,
          const double* A, const int lda, const double& beta, double* C, const int ldc)
{
    CHECK_CUBLAS(cublasDgeam(handle, GetCublasOperation(transa), CUBLAS_OP_N, m, n, &alpha, A, lda, &beta, C, ldc,
                             C, ldc));
}
static inline
void geam(cublasHandle_t& handle, const char transa, const int m, const int n, const std::complex<double>& alpha,
          const std::complex<double>* A, const int lda, const std::complex<double>& beta, std::complex<double>* C,
          const int ldc)
{
    CHECK_CUBLAS(cublasZgeam(handle, GetCublasOperation(transa), CUBLAS_OP_N, m, n,
                             reinterpret_cast<const cuDoubleComplex*>(&alpha),
                             reinterpret_cast<const cuDoubleComplex*>(A), lda,
                             reinterpret_cast<const cuDoubleComplex*>(&beta),
                             reinterpret_cast<cuDoubleComplex*>(C), ldc,
                             reinterpret_cast<cuDoubleComplex*>(C), ldc));
}

//! B = alpha * op(A)^-1 * B (side 'L') or alpha * B * op(A)^-1 (side 'R').
static inline
void trsm(cublasHandle_t& handle, const char side, const char uplo, const char transa, const char diag, const int m,
          const int n, const double& alpha, const double* A, const int lda, double* B, const int ldb)
{
    CHECK_CUBLAS(cublasDtrsm(handle, cublas_side_mode(side), cublas_fill_mode(uplo), GetCublasOperation(transa),
                             cublas_diag_type(diag), m, n, &alpha, A, lda, B, ldb));
}
static inline
void trsm(cublasHandle_t& handle, const char side, const char uplo, const char transa, const char diag, const int m,
          const int n, const std::complex<double>& alpha, const std::complex<double>* A, const int lda,
          std::complex<double>* B, const int ldb)
{
    CHECK_CUBLAS(cublasZtrsm(handle, cublas_side_mode(side), cublas_fill_mode(uplo), GetCublasOperation(transa),
                             cublas_diag_type(diag), m, n, reinterpret_cast<const cuDoubleComplex*>(&alpha),
                             reinterpret_cast<const cuDoubleComplex*>(A), lda,
                             reinterpret_cast<cuDoubleComplex*>(B), ldb));
}

//! C = alpha * A * B + beta * C (side 'L') or alpha * B * A + beta * C (side
//! 'R') with the uplo triangle of Hermitian (symmetric) A.
static inline
void hemm(cublasHandle_t& handle, const char side, const char uplo, const int m, const int n, const double& alpha,
          const double* A, const int lda, const double* B, const int ldb, const double& beta, double* C,
          const int ldc)
{
    CHECK_CUBLAS(cublasDsymm(handle, cublas_side_mode(side), cublas_fill_mode(uplo), m, n, &alpha, A, lda, B, ldb,
                             &beta, C, ldc));
}
static inline
void hemm(cublasHandle_t& handle, const char side, const char uplo, const int m, const int n,
          const std::complex<double>& alpha, const std::complex<double>* A, const int lda,
          const std::complex<double>* B, const int ldb, const std::complex<double>& beta,
          std::complex<double>* C, const int ldc)
{
    CHECK_CUBLAS(cublasZhemm(handle, cublas_side_mode(side), cublas_fill_mode(uplo), m, n,
                             reinterpret_cast<const cuDoubleComplex*>(&alpha),
                             reinterpret_cast<const cuDoubleComplex*>(A), lda,
                             reinterpret_cast<const cuDoubleComplex*>(B), ldb,
                             reinterpret_cast<const cuDoubleComplex*>(&beta),
                             reinterpret_cast<cuDoubleComplex*>(C), ldc));
}

//! The uplo triangle of C = alpha * op(A) op(B)^H + conj(alpha) * op(B) op(A)^H
//! + beta * C, op = 'N' or 'C' ('T' for double).
static inline
void her2k(cublasHandle_t& handle, const char uplo, const char trans, const int n, const int k, const double& alpha,
           const double* A, const int lda, const double* B, const int ldb, const double beta, double* C,
           const int ldc)
{
    const char t = (trans == 'N' || trans == 'n') ? 'N' : 'T';
    CHECK_CUBLAS(cublasDsyr2k(handle, cublas_fill_mode(uplo), GetCublasOperation(t), n, k, &alpha, A, lda, B, ldb,
                              &beta, C, ldc));
}
static inline
void her2k(cublasHandle_t& handle, const char uplo, const char trans, const int n, const int k,
           const std::complex<double>& alpha, const std::complex<double>* A, const int lda,
           const std::complex<double>* B, const int ldb, const double beta, std::complex<double>* C, const int ldc)
{
    const char t = (trans == 'N' || trans == 'n') ? 'N' : 'C';
    CHECK_CUBLAS(cublasZher2k(handle, cublas_fill_mode(uplo), GetCublasOperation(t), n, k,
                              reinterpret_cast<const cuDoubleComplex*>(&alpha),
                              reinterpret_cast<const cuDoubleComplex*>(A), lda,
                              reinterpret_cast<const cuDoubleComplex*>(B), ldb, &beta,
                              reinterpret_cast<cuDoubleComplex*>(C), ldc));
}

} // namespace cuBlasConnector
} // namespace container

#endif // BASE_THIRD_PARTY_CUBLAS_H_
