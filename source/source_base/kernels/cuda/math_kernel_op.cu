#include "source_base/module_device/memory_op.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/base/third_party/cublas.h"

#include <base/macros/macros.h>
#include <cuda_runtime.h>
#include <algorithm>
#include <thrust/complex.h>
#include <thrust/execution_policy.h>
#include <thrust/inner_product.h>
namespace ModuleBase {
namespace
{
// Shape thresholds for the cuBLAS ZGEMM3M dispatch. These are empirical
// crossover points, not physical constants.
constexpr int zgemm3m_min_m = 128;
constexpr int zgemm3m_min_k = 64;
constexpr int zgemm3m_min_n = 128;
constexpr int zgemm3m_tall_n = 64;
constexpr int zgemm3m_tall_k = 4096;
constexpr int zgemm3m_large_dim = 4096;
} // namespace
template <typename T>
struct GetTypeThrust {
    using type = T;
};

template <>
struct GetTypeThrust<std::complex<float>> {
    using type = thrust::complex<float>; /**< The return type specialization for std::complex<float>. */
};

template <>
struct GetTypeThrust<std::complex<double>> {
    using type = thrust::complex<double>; /**< The return type specialization for std::complex<float>. */
};

static cublasHandle_t cublas_handle = nullptr;

void xdot_wrapper(const int &n, const float * x, const int &incx, const float * y, const int &incy, float &result) {
    CHECK_CUBLAS(cublasSdot(cublas_handle, n, x, incx, y, incy, &result));
}

void xdot_wrapper(const int &n, const double * x, const int &incx, const double * y, const int &incy, double &result) {
    CHECK_CUBLAS(cublasDdot(cublas_handle, n, x, incx, y, incy, &result));
}

void createGpuBlasHandle(){
    if (cublas_handle == nullptr) {
        CHECK_CUBLAS(cublasCreate(&cublas_handle));
    }
}

void destoryBLAShandle(){
    if (cublas_handle != nullptr) {
        CHECK_CUBLAS(cublasDestroy(cublas_handle));
        cublas_handle = nullptr;
    }
}

// template <typename FPTYPE>
// __forceinline__ __device__ void warp_reduce(FPTYPE& val) {
//     for (int offset = 16; offset > 0; offset >>= 1)
//         val += __shfl_down_sync(full_mask, val, offset);
// }
template <>
void scal_op<float, base_device::DEVICE_GPU>::operator()(const int& N,
                                                         const std::complex<float>* alpha,
                                                         std::complex<float>* X,
                                                         const int& incx)
{
    container::cuBlasConnector::scal(cublas_handle, N, *alpha, X, incx);
}

template <>
void scal_op<double, base_device::DEVICE_GPU>::operator()(const int& N,
                                                          const std::complex<double>* alpha,
                                                          std::complex<double>* X,
                                                          const int& incx)
{
    container::cuBlasConnector::scal(cublas_handle, N, *alpha, X, incx);
}

template <>
void axpy_op<double, base_device::DEVICE_GPU>::operator()(const int& N,
                                                          const double* alpha,
                                                          const double* X,
                                                          const int& incX,
                                                          double* Y,
                                                          const int& incY)
{
    CHECK_CUBLAS(cublasDaxpy(cublas_handle, N, alpha, X, incX, Y, incY));
}

template <>
void axpy_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(const int& N,
                                                                       const std::complex<float>* alpha,
                                                                       const std::complex<float>* X,
                                                                       const int& incX,
                                                                       std::complex<float>* Y,
                                                                       const int& incY)
{
    container::cuBlasConnector::axpy(cublas_handle, N, *alpha, X, incX, Y, incY);
}

template <>
void axpy_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(const int& N,
                                                                        const std::complex<double>* alpha,
                                                                        const std::complex<double>* X,
                                                                        const int& incX,
                                                                        std::complex<double>* Y,
                                                                        const int& incY)
{
    container::cuBlasConnector::axpy(cublas_handle, N, *alpha, X, incX, Y, incY);
}


template <typename T>
__global__ void matrix_transpose_kernel(
        const int row,
        const int col,
    const T* in,
    T* out)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < row)
    {
        for (int j = 0; j < col; j++)
        {
            out[j * row + i] = in[i * col + j];
        }
    }
}

template <typename T>
__global__ void matrix_copy_kernel(const int n1, const int n2, const T* A, const int LDA, T* B, const int LDB)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;

    if (i < n1 && j < n2)
    {
        B[i * LDB + j] = A[i * LDA + j];
    }
}

template <typename T, typename Real>
__global__ void matrix_multiply_vector_kernel(const int m, const int n, T *a, const int lda, const Real *b, const Real alpha, T *c, const int ldc){
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    int col = blockIdx.y * blockDim.y + threadIdx.y;
    if (col >= n || row >= m) return;
    c[col * ldc + row] = a[col * lda + row] * b[col] * alpha;
}

template <>
void gemv_op<double, base_device::DEVICE_GPU>::operator()(const char& trans,
                                                          const int& m,
                                                          const int& n,
                                                          const double* alpha,
                                                          const double* A,
                                                          const int& lda,
                                                          const double* X,
                                                          const int& incx,
                                                          const double* beta,
                                                          double* Y,
                                                          const int& incy)
{
    cublasOperation_t cutrans = GetCublasOperation(trans, false);
    CHECK_CUBLAS(cublasDgemv(cublas_handle, cutrans, m, n, alpha, A, lda, X, incx, beta, Y, incy));
}

template <>
void gemv_op<float, base_device::DEVICE_GPU>::operator()(const char& trans,
                                                          const int& m,
                                                          const int& n,
                                                          const float* alpha,
                                                          const float* A,
                                                          const int& lda,
                                                          const float* X,
                                                          const int& incx,
                                                          const float* beta,
                                                          float* Y,
                                                          const int& incy)
{
    cublasOperation_t cutrans = GetCublasOperation(trans, false);
    CHECK_CUBLAS(cublasSgemv(cublas_handle, cutrans, m, n, alpha, A, lda, X, incx, beta, Y, incy));
}



template <>
void gemv_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(const char& trans,
                                                                       const int& m,
                                                                       const int& n,
                                                                       const std::complex<float>* alpha_in,
                                                                       const std::complex<float>* A,
                                                                       const int& lda,
                                                                       const std::complex<float>* X,
                                                                       const int& incx,
                                                                       const std::complex<float>* beta_in,
                                                                       std::complex<float>* Y,
                                                                       const int& incy)
{
    cublasOperation_t cutrans = GetCublasOperation(trans, true);
    cuFloatComplex alpha = make_cuFloatComplex(alpha_in->real(), alpha_in->imag());
    cuFloatComplex beta = make_cuFloatComplex(beta_in->real(), beta_in->imag());
    CHECK_CUBLAS(cublasCgemv(cublas_handle, cutrans, m, n, &alpha, (cuFloatComplex*)A, lda, (cuFloatComplex*)X, incx, &beta, (cuFloatComplex*)Y, incy));
}

template <>
void gemv_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(const char& trans,
                                                                        const int& m,
                                                                        const int& n,
                                                                        const std::complex<double>* alpha_in,
                                                                        const std::complex<double>* A,
                                                                        const int& lda,
                                                                        const std::complex<double>* X,
                                                                        const int& incx,
                                                                        const std::complex<double>* beta_in,
                                                                        std::complex<double>* Y,
                                                                        const int& incy)
{
    cublasOperation_t cutrans = GetCublasOperation(trans, true);
    cuDoubleComplex alpha = make_cuDoubleComplex(alpha_in->real(), alpha_in->imag());
    cuDoubleComplex beta = make_cuDoubleComplex(beta_in->real(), beta_in->imag());
    // icpc and nvcc have some compatible problems
    // We must use cuDoubleComplex instead of converting std::complex<double>* to cuDoubleComplex*
    CHECK_CUBLAS(cublasZgemv(cublas_handle, cutrans, m, n, &alpha, (cuDoubleComplex*)A, lda, (cuDoubleComplex*)X, incx, &beta, (cuDoubleComplex*)Y, incy));
}


template <>
void trmm_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(
    const char& side, const char& uplo, const char& trans, const char& diag,
    const int& m, const int& n, const std::complex<float>* alpha,
    const std::complex<float>* a, const int& lda, std::complex<float>* b, const int& ldb)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    const cublasSideMode_t gpu_side = side == 'L' ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT;
    const cublasFillMode_t gpu_uplo = uplo == 'U' ? CUBLAS_FILL_MODE_UPPER : CUBLAS_FILL_MODE_LOWER;
    const cublasOperation_t gpu_trans = GetCublasOperation(trans, true);
    const cublasDiagType_t gpu_diag = diag == 'U' ? CUBLAS_DIAG_UNIT : CUBLAS_DIAG_NON_UNIT;
    const cuComplex gpu_alpha = make_cuComplex(alpha->real(), alpha->imag());
    const cuComplex* gpu_a = reinterpret_cast<const cuComplex*>(a);
    cuComplex* gpu_b = reinterpret_cast<cuComplex*>(b);
    // TRMM permits identical input/output B with the same leading dimension.
    CHECK_CUBLAS(cublasCtrmm(cublas_handle, gpu_side, gpu_uplo, gpu_trans, gpu_diag,
                            m, n, &gpu_alpha, gpu_a, lda, gpu_b, ldb, gpu_b, ldb));
}

template <>
void trmm_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(
    const char& side, const char& uplo, const char& trans, const char& diag,
    const int& m, const int& n, const std::complex<double>* alpha,
    const std::complex<double>* a, const int& lda, std::complex<double>* b, const int& ldb)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    const cublasSideMode_t gpu_side = side == 'L' ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT;
    const cublasFillMode_t gpu_uplo = uplo == 'U' ? CUBLAS_FILL_MODE_UPPER : CUBLAS_FILL_MODE_LOWER;
    const cublasOperation_t gpu_trans = GetCublasOperation(trans, true);
    const cublasDiagType_t gpu_diag = diag == 'U' ? CUBLAS_DIAG_UNIT : CUBLAS_DIAG_NON_UNIT;
    const cuDoubleComplex gpu_alpha = make_cuDoubleComplex(alpha->real(), alpha->imag());
    const cuDoubleComplex* gpu_a = reinterpret_cast<const cuDoubleComplex*>(a);
    cuDoubleComplex* gpu_b = reinterpret_cast<cuDoubleComplex*>(b);
    // TRMM permits identical input/output B with the same leading dimension.
    CHECK_CUBLAS(cublasZtrmm(cublas_handle, gpu_side, gpu_uplo, gpu_trans, gpu_diag,
                            m, n, &gpu_alpha, gpu_a, lda, gpu_b, ldb, gpu_b, ldb));
}

template <>
void gemm_op<float, base_device::DEVICE_GPU>::operator()(const char& transa,
                                                         const char& transb,
                                                         const int& m,
                                                         const int& n,
                                                         const int& k,
                                                         const float* alpha,
                                                         const float* a,
                                                         const int& lda,
                                                         const float* b,
                                                         const int& ldb,
                                                         const float* beta,
                                                         float* c,
                                                         const int& ldc)
{
    cublasOperation_t cutransA = GetCublasOperation(transa, false);
    cublasOperation_t cutransB = GetCublasOperation(transb, false);
    CHECK_CUBLAS(cublasSgemm(cublas_handle, cutransA, cutransB, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc));
}

template <>
void gemm_op<double, base_device::DEVICE_GPU>::operator()(const char& transa,
                                                          const char& transb,
                                                          const int& m,
                                                          const int& n,
                                                          const int& k,
                                                          const double* alpha,
                                                          const double* a,
                                                          const int& lda,
                                                          const double* b,
                                                          const int& ldb,
                                                          const double* beta,
                                                          double* c,
                                                          const int& ldc)
{
    cublasOperation_t cutransA = GetCublasOperation(transa, false);
    cublasOperation_t cutransB = GetCublasOperation(transb, false);
    CHECK_CUBLAS(cublasDgemm(cublas_handle, cutransA, cutransB, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc));
}

template <>
void gemm_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(const char& transa,
                                                                       const char& transb,
                                                                       const int& m,
                                                                       const int& n,
                                                                       const int& k,
                                                                       const std::complex<float>* alpha,
                                                                       const std::complex<float>* a,
                                                                       const int& lda,
                                                                       const std::complex<float>* b,
                                                                       const int& ldb,
                                                                       const std::complex<float>* beta,
                                                                       std::complex<float>* c,
                                                                       const int& ldc)
{
    cublasOperation_t cutransA = GetCublasOperation(transa, true);
    cublasOperation_t cutransB = GetCublasOperation(transb, true);
    const cuComplex alpha_cu = make_cuComplex(alpha->real(), alpha->imag());
    const cuComplex beta_cu = make_cuComplex(beta->real(), beta->imag());
    const cuComplex* a_cu = reinterpret_cast<const cuComplex*>(a);
    const cuComplex* b_cu = reinterpret_cast<const cuComplex*>(b);
    cuComplex* c_cu = reinterpret_cast<cuComplex*>(c);
    // Bound rounding error in long single-precision conjugate inner products.
    constexpr int block = 2048;
    if (cutransA == CUBLAS_OP_C && cutransB == CUBLAS_OP_N && k > block)
    {
        const cuComplex one = make_cuComplex(1.0f, 0.0f);
        for (int offset = 0; offset < k; offset += block)
        {
            const cuComplex* block_beta = offset == 0 ? &beta_cu : &one;
            CHECK_CUBLAS(cublasCgemm(cublas_handle, cutransA, cutransB, m, n, std::min(block, k - offset),
                &alpha_cu, a_cu + offset, lda, b_cu + offset, ldb, block_beta, c_cu, ldc));
        }
    }
    else
    {
        CHECK_CUBLAS(cublasCgemm(cublas_handle, cutransA, cutransB, m, n, k,
                                 &alpha_cu, a_cu, lda, b_cu, ldb, &beta_cu, c_cu, ldc));
    }
}

template <>
void gemm_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(const char& transa,
                                                                        const char& transb,
                                                                        const int& m,
                                                                        const int& n,
                                                                        const int& k,
                                                                        const std::complex<double>* alpha,
                                                                        const std::complex<double>* a,
                                                                        const int& lda,
                                                                        const std::complex<double>* b,
                                                                        const int& ldb,
                                                                        const std::complex<double>* beta,
                                                                        std::complex<double>* c,
                                                                        const int& ldc)
{
    cublasOperation_t cutransA = GetCublasOperation(transa, true);
    cublasOperation_t cutransB = GetCublasOperation(transb, true);
    if (cublas_handle == nullptr) {
        CHECK_CUBLAS(cublasCreate(&cublas_handle));
    }
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha->real(), alpha->imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta->real(), beta->imag());
    const cuDoubleComplex* a_cu = reinterpret_cast<const cuDoubleComplex*>(a);
    const cuDoubleComplex* b_cu = reinterpret_cast<const cuDoubleComplex*>(b);
    cuDoubleComplex* c_cu = reinterpret_cast<cuDoubleComplex*>(c);
    // Three real products reduce arithmetic for wide complex GEMMs. Narrow or
    // small products retain the conventional complex accumulation order.
    const bool use_zgemm3m = m >= zgemm3m_min_m && k >= zgemm3m_min_k
                             && (n >= zgemm3m_min_n
                                 || (transa == 'C' && transb == 'N' && n >= zgemm3m_tall_n
                                     && k >= zgemm3m_tall_k))
                             && (m >= zgemm3m_large_dim || n >= zgemm3m_large_dim || k >= zgemm3m_large_dim);
    if (use_zgemm3m)
    {
        CHECK_CUBLAS(cublasZgemm3m(cublas_handle, cutransA, cutransB, m, n, k,
                                   &alpha_cu, a_cu, lda, b_cu, ldb, &beta_cu, c_cu, ldc));
        return;
    }
    CHECK_CUBLAS(cublasZgemm(cublas_handle, cutransA, cutransB, m, n, k,
                             &alpha_cu, a_cu, lda, b_cu, ldb, &beta_cu, c_cu, ldc));
}

void gemm_strided_batched_gpu(char transa, char transb, int m, int n, int k,
                              const std::complex<double>& alpha, const std::complex<double>* a,
                              int lda, long long stride_a, const std::complex<double>* b,
                              int ldb, long long stride_b, const std::complex<double>& beta,
                              std::complex<double>* c, int ldc, long long stride_c, int batches)
{
    if (cublas_handle == nullptr)
    {
        CHECK_CUBLAS(cublasCreate(&cublas_handle));
    }
    const cuDoubleComplex alpha_cu = make_cuDoubleComplex(alpha.real(), alpha.imag());
    const cuDoubleComplex beta_cu = make_cuDoubleComplex(beta.real(), beta.imag());
    const cublasOperation_t cutransA = GetCublasOperation(transa, true);
    const cublasOperation_t cutransB = GetCublasOperation(transb, true);
    const cuDoubleComplex* a_cu = reinterpret_cast<const cuDoubleComplex*>(a);
    const cuDoubleComplex* b_cu = reinterpret_cast<const cuDoubleComplex*>(b);
    cuDoubleComplex* c_cu = reinterpret_cast<cuDoubleComplex*>(c);
    CHECK_CUBLAS(cublasZgemmStridedBatched(cublas_handle, cutransA, cutransB, m, n, k,
                                           &alpha_cu, a_cu, lda, stride_a, b_cu, ldb, stride_b,
                                           &beta_cu, c_cu, ldc, stride_c, batches));
}

template <>
void matrixTranspose_op<double, base_device::DEVICE_GPU>::operator()(const int& row,
                                                                     const int& col,
                                                                     const double* input_matrix,
                                                                     double* output_matrix)
{
    double* device_temp = nullptr;
    base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>()(device_temp, row * col);

    if (row == col)
    {
        double ONE = 1.0, ZERO = 0.0;

        // use 'geam' API todo transpose.
        CHECK_CUBLAS(cublasDgeam(cublas_handle, CUBLAS_OP_T, CUBLAS_OP_N, col, row, &ONE, input_matrix, col, &ZERO, input_matrix, col, device_temp, col));
    }
    else
    {
        int thread = 1024;
        int block = (row + col + thread - 1) / thread;
        matrix_transpose_kernel<double> <<<block, thread >>> (row, col, input_matrix, device_temp);

        CHECK_CUDA_SYNC();
    }

    base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_GPU>()(
        output_matrix,
        device_temp,
        row * col);

    base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>()(device_temp);
}

template <>
void matrixTranspose_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(
    const int& row,
    const int& col,
    const std::complex<float>* input_matrix,
    std::complex<float>* output_matrix)
{
    std::complex<float>* device_temp = nullptr;
    base_device::memory::resize_memory_op<std::complex<float>, base_device::DEVICE_GPU>()(device_temp, row * col);

    if (row == col)
    {
        const cuComplex one = make_cuComplex(1.0f, 0.0f);
        const cuComplex zero = make_cuComplex(0.0f, 0.0f);
        const cuComplex* input = reinterpret_cast<const cuComplex*>(input_matrix);
        CHECK_CUBLAS(cublasCgeam(cublas_handle, CUBLAS_OP_T, CUBLAS_OP_N, col, row,
                                 &one, input, col, &zero, input, col, reinterpret_cast<cuComplex*>(device_temp), col));
    } else
    {
        int thread = 1024;
        int block = (row + col + thread - 1) / thread;
        matrix_transpose_kernel<thrust::complex<float>> <<<block, thread >>> (row, col, (thrust::complex<float>*)input_matrix, (thrust::complex<float>*)device_temp);

        CHECK_CUDA_SYNC();
    }

    base_device::memory::synchronize_memory_op<std::complex<float>, base_device::DEVICE_GPU, base_device::DEVICE_GPU>()(
        output_matrix,
        device_temp,
        row * col);

    base_device::memory::delete_memory_op<std::complex<float>, base_device::DEVICE_GPU>()(device_temp);

    CHECK_CUDA_SYNC();

}

template <>
void matrixTranspose_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(
    const int& row,
    const int& col,
    const std::complex<double>* input_matrix,
    std::complex<double>* output_matrix)
{
    std::complex<double>* device_temp = nullptr;
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(device_temp, row * col);

    if (row == col)
    {
        double2 ONE, ZERO;
        ONE.x = 1.0;
        ONE.y = 0.0;
        ZERO.x = ZERO.y = 0.0;

        // use 'geam' API todo transpose.
        CHECK_CUBLAS(cublasZgeam(cublas_handle, CUBLAS_OP_T, CUBLAS_OP_N, col, row, &ONE, (double2*)input_matrix, col, &ZERO, (double2*)input_matrix, col, (double2*)device_temp, col));
    } else
    {
        int thread = 1024;
        int block = (row + col + thread - 1) / thread;
        matrix_transpose_kernel<thrust::complex<double>> <<<block, thread >>> (row, col, (thrust::complex<double>*)input_matrix, (thrust::complex<double>*)device_temp);
        CHECK_CUDA_SYNC();
    }

    base_device::memory::synchronize_memory_op<std::complex<double>,
                                               base_device::DEVICE_GPU,
                                               base_device::DEVICE_GPU>()(output_matrix, device_temp, row * col);

    base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(device_temp);
}

template <>
void matrixCopy<double, base_device::DEVICE_GPU>::operator()(const int& n1,
                                                             const int& n2,
                                                             const double* A,
                                                             const int& LDA,
                                                             double* B,
                                                             const int& LDB)
{
    const dim3 blockSize(16, 16);
    const dim3 gridSize((n1 + blockSize.x - 1) / blockSize.x, (n2 + blockSize.y - 1) / blockSize.y);
    matrix_copy_kernel<double> <<<gridSize, blockSize >>> (n1, n2, A, LDA, B, LDB);
    CHECK_CUDA_SYNC();
}
template <>
void matrixCopy<std::complex<float>, base_device::DEVICE_GPU>::operator()(const int& n1,
                                                                          const int& n2,
                                                                          const std::complex<float>* A,
                                                                          const int& LDA,
                                                                          std::complex<float>* B,
                                                                          const int& LDB)
{
    const dim3 blockSize(16, 16);
    const dim3 gridSize((n1 + blockSize.x - 1) / blockSize.x, (n2 + blockSize.y - 1) / blockSize.y);
    matrix_copy_kernel<thrust::complex<float>> <<<gridSize, blockSize >>> (n1, n2, reinterpret_cast<const thrust::complex<float>*>(A), LDA, reinterpret_cast<thrust::complex<float>*>(B), LDB);
    CHECK_CUDA_SYNC();

}
template <>
void matrixCopy<std::complex<double>, base_device::DEVICE_GPU>::operator()(const int& n1,
                                                                           const int& n2,
                                                                           const std::complex<double>* A,
                                                                           const int& LDA,
                                                                           std::complex<double>* B,
                                                                           const int& LDB)
{
    const dim3 blockSize(16, 16);
    const dim3 gridSize((n1 + blockSize.x - 1) / blockSize.x, (n2 + blockSize.y - 1) / blockSize.y);
    matrix_copy_kernel<thrust::complex<double>> <<<gridSize, blockSize >>> (n1, n2, reinterpret_cast<const thrust::complex<double>*>(A), LDA, reinterpret_cast<thrust::complex<double>*>(B), LDB);
    CHECK_CUDA_SYNC();
}

template <>
void matrix_mul_vector_op<double, base_device::DEVICE_GPU>::operator()(const int &m, const int &n,
                  double *a, const int &lda, const double *b, const double alpha, double *c, const int &ldc){
    dim3 thread(16, 16, 1);
    dim3 block((m + thread.x - 1) / thread.x, (n + thread.y - 1) / thread.y, 1);
    matrix_multiply_vector_kernel<double, double> <<<block, thread >>>(m, n, a, lda,
    b, alpha, c, ldc);
    CHECK_CUDA_SYNC();
}

template <>
void matrix_mul_vector_op<std::complex<float>, base_device::DEVICE_GPU>::operator()(const int &m, const int &n,
                  std::complex<float> *a, const int &lda, const float *b, const float alpha, std::complex<float> *c, const int &ldc){
    dim3 thread(16, 16, 1);
    dim3 block((m + thread.x - 1) / thread.x, (n + thread.y - 1) / thread.y, 1);
    matrix_multiply_vector_kernel<thrust::complex<float>, float> <<<block, thread >>>(m, n, reinterpret_cast<thrust::complex<float>*>(a), lda,
    b, alpha, reinterpret_cast<thrust::complex<float>*>(c), ldc);
    CHECK_CUDA_SYNC();
}

template <>
void matrix_mul_vector_op<std::complex<double>, base_device::DEVICE_GPU>::operator()(const int &m, const int &n,
                  std::complex<double> *a, const int &lda, const double *b, const double alpha, std::complex<double> *c, const int &ldc)
{
    dim3 thread(16, 16, 1);
    dim3 block((m + thread.x - 1) / thread.x, (n + thread.y - 1) / thread.y, 1);
    matrix_multiply_vector_kernel<thrust::complex<double>, double> <<<block, thread >>>(m, n, reinterpret_cast<thrust::complex<double>*>(a), lda,
    b, alpha, reinterpret_cast<thrust::complex<double>*>(c), ldc);
    CHECK_CUDA_SYNC();
}

// Explicitly instantiate functors for the types of functor registered.

template struct matrixCopy<std::complex<float>, base_device::DEVICE_GPU>;
template struct matrixCopy<double, base_device::DEVICE_GPU>;
template struct matrixCopy<std::complex<double>, base_device::DEVICE_GPU>;

template struct matrix_mul_vector_op<std::complex<float>, base_device::DEVICE_GPU>;
template struct matrix_mul_vector_op<double, base_device::DEVICE_GPU>;
template struct matrix_mul_vector_op<std::complex<double>, base_device::DEVICE_GPU>;
}  // namespace ModuleBase
