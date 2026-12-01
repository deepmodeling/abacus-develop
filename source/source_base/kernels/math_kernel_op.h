// TODO: This is a temperary location for these functions.
// And will be moved to a global module(module base) later.
#ifndef MODULE_HSOLVER_MATH_KERNEL_H
#define MODULE_HSOLVER_MATH_KERNEL_H

#include "source_base/macros.h"


#include "source_base/module_device/memory_op.h"
#include "source_base/module_device/types.h"

#if defined(__CUDA) || defined(__UT_USE_CUDA)
#include <cuda_runtime.h>

#include "cublas_v2.h"
#endif //__CUDA || __UT_USE_CUDA

namespace ModuleBase {

/** Compute the upper triangle of column-major X^H X in double precision.
 * X has dim valid rows, bands columns and leading dimension ld. Output has
 * leading dimension bands; its lower triangle is not read or written.
 * Pointers belong to CPU. The caller completes the Hermitian matrix.
 */
void gram_herk_cpu(int ld, int dim, int bands, const std::complex<double>* x,
                   std::complex<double>* output);

//---------------------------------------------------------------------------------
//-----------------------------0. Tool Functions-----------------------------------
//---------------------------------------------------------------------------------
inline std::complex<double> set_real_tocomplex(const std::complex<double> &x) {
  return {x.real(), 0.0};
}

inline std::complex<float> set_real_tocomplex(const std::complex<float> &x) {
  return {x.real(), 0.0};
}

inline double set_real_tocomplex(const double &x) { return x; }

inline float set_real_tocomplex(const float &x) { return x; }

inline std::complex<double> get_conj(const std::complex<double> &x) {
  return {x.real(), -x.imag()};
}

inline std::complex<float> get_conj(const std::complex<float> &x) {
  return {x.real(), -x.imag()};
}

inline double get_conj(const double &x) { return x; }

inline float get_conj(const float &x) { return x; }


//---------------------------------------------------------------------------------
//-----------------------------1. Vector Operations--------------------------------
//---------------------------------------------------------------------------------
template <typename FPTYPE, typename Device> struct scal_op {
  /// @brief x = alpha * x, where alpha and x are complex numbers
  ///
  /// Input Parameters
  /// \param N : array size
  /// \param alpha : input constant
  /// \param X : input array
  /// \param incx : computing strip of array X
  ///
  /// Output Parameters
  /// \param X : output array
  void operator()(const int &N,
                  const std::complex<FPTYPE> *alpha, std::complex<FPTYPE> *X,
                  const int &incx);
};

template <typename T, typename Device> struct vector_mul_real_op {
  using Real = typename GetTypeReal<T>::type;
  /// @brief result[i] = vector[i] * constant, where vector is complex number and constant is real number。
  ///        It is different from the scal_op, which is used to multiply a complex number by a complex number.
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param vector : input array
  /// \param constant : input constant
  ///
  /// Output Parameters
  /// \param result : output array
  /// \note Use mulitple instead of divide. It is faster.
  void operator()(const int dim, T* result, const T* vector, const Real constant);
};

// vector operator: result[i] = vector1[i] * vector2[i]
template <typename T, typename Device, typename Operand> struct vector_mul_vector_op {
  /// @brief result[i] = vector1[i] * vector2[i]
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param vector1 : input array A
  /// \param vector2 : input array B
  /// \param add : flag to control whether to add the result to the output array
  ///
  /// Output Parameters
  /// \param result : output array
  void operator()(const int& dim, T* result, const T* vector1, const Operand* vector2, const bool& add);
};

template <typename T, typename Operand>
struct vector_mul_vector_op<T, base_device::DEVICE_CPU, Operand> {
  void operator()(const int &dim, T *result, const T *vector1,
                  const Operand *vector2, const bool &add) {
    if (dim <= 0) {
      return;
    }
    if (add) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int i = 0; i < dim; i++) {
        result[i] += vector1[i] * vector2[i];
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int i = 0; i < dim; i++) {
        result[i] = vector1[i] * vector2[i];
      }
    }
  }
};

// vector operator: result[i] = vector[i] / constant
template <typename T, typename Device> struct vector_div_constant_op {
  using Real = typename GetTypeReal<T>::type;
  /// @brief result[i] = vector[i] / constant
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param vector : input array
  /// \param constant : input constant
  ///
  /// Output Parameters
  /// \param result : output array
  void operator()(const int& dim, T* result, const T* vector, const Real constant);
};

// vector operator: result[i] = vector1[i] / vector2[i]
template <typename T, typename Device, typename Operand> struct vector_div_vector_op {
  /// @brief result[i] = vector1[i] / vector2[i]
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param vector1 : input array A
  /// \param vector2 : input array B
  ///
  /// Output Parameters
  /// \param result : output array
  void operator()(const int &dim, T *result, const T *vector1,
                  const Operand *vector2);
};

template <typename T, typename Operand>
struct vector_div_vector_op<T, base_device::DEVICE_CPU, Operand> {
  void operator()(const int &dim, T *result, const T *vector1,
                  const Operand *vector2) {
    if (dim <= 0) {
      return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < dim; i++) {
      result[i] = vector1[i] / vector2[i];
    }
  }
};

//  compute Y = alpha * X + Y
template <typename T, typename Device> struct axpy_op {
  /// @brief Y = alpha * X + Y
  ///
  /// Input Parameters
  /// \param N : array size
  /// \param alpha : input constant alpha
  /// \param X : input array X
  /// \param incX : computing strip of X
  /// \param Y : computing strip of Y
  /// \param incY : computing strip of Y
  ///
  /// Output Parameters
  /// \param Y : output array Y
  void operator()(const int &N, const T *alpha, const T *X,
                  const int &incX, T *Y, const int &incY);
};

// vector operator: result[i] = vector1[i] * constant1 + vector2[i] * constant2
template <typename T, typename Device, typename Scalar>
struct vector_add_vector_op {
  /// @brief result[i] = vector1[i] * constant1 + vector2[i] * constant2
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param vector1 : input array A
  /// \param constant1 : input constant a
  /// \param vector2 : input array B
  /// \param constant2 : input constant b
  ///
  /// Output Parameters
  /// \param result : output array
  void operator()(const int &dim, T *result, const T *vector1,
                  const Scalar constant1, const T *vector2, const Scalar constant2);
};

template <typename T, typename Scalar>
struct vector_add_vector_op<T, base_device::DEVICE_CPU, Scalar> {
  void operator()(const int &dim, T *result, const T *vector1,
                  const Scalar constant1, const T *vector2,
                  const Scalar constant2) {
    if (dim <= 0) {
      return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < dim; i++) {
      result[i] = vector1[i] * constant1 + vector2[i] * constant2;
    }
  }
};

template <typename T, typename Device> struct dot_real_op {
  using Real = typename GetTypeReal<T>::type;
  /// @brief dot_real_op computes the dot product of the given complex
  /// arrays(treated as float arrays). And there's may have MPI communications
  /// while enabling planewave parallization strategy.
  ///
  /// Input Parameters
  /// \param dim : array size
  /// \param psi_L : input array A
  /// \param psi_R : input array B
  /// \param reduce : flag to control whether to perform the MPI communications
  ///
  /// \return
  /// FPTYPE : dot product result
  Real operator()(const int &dim, const T *psi_L,
                  const T *psi_R, const bool reduce = true);
};


//---------------------------------------------------------------------------------
//-----------------------------2. Matrix Operations--------------------------------
//---------------------------------------------------------------------------------

// compute y = alpha * op(A) * x + beta * y
template <typename T, typename Device> struct gemv_op {
  /// @brief y = alpha * op(A) * x + beta * y
  ///
  /// Input Parameters
  /// \param trans : whether to transpose A
  /// \param m : first dimension of matrix
  /// \param n : second dimension of matrix
  /// \param alpha : input constant alpha
  /// \param A : input matrix A
  /// \param lda : leading dimention of A
  /// \param X : input array X
  /// \param incx : computing strip of X
  /// \param beta : input constant beta
  /// \param Y : input array Y
  /// \param incy : computing strip of Y
  ///
  /// Output Parameters
  /// \param Y : output array Y
  void operator()(const char &trans, const int &m,
                  const int &n, const T *alpha, const T *A, const int &lda,
                  const T *X, const int &incx, const T *beta, T *Y,
                  const int &incy);
};

template <typename T, typename Device> struct trmm_op
{
    /// @brief In-place column-major B = alpha*op(A)*B or B = alpha*B*op(A).
    /// @param side 'L' for left multiplication, 'R' for right multiplication.
    /// @param uplo Stored triangle of A: 'U' or 'L'.
    /// @param trans Operation on A: 'N', 'T' or 'C'.
    /// @param diag 'U' for an implicit unit diagonal, 'N' for an explicit diagonal.
    /// @param m Number of rows of B.
    /// @param n Number of columns of B.
    /// @param alpha Host scalar multiplying the product.
    /// @param a Triangular matrix on Device, stored separately from B.
    /// @param lda Leading dimension of A, whose order is m (left) or n (right).
    /// @param b Input/output matrix on Device; row padding is preserved.
    /// @param ldb Leading dimension of B. Empty matrices are no-ops.
    void operator()(const char& side, const char& uplo, const char& trans, const char& diag,
                    const int& m, const int& n, const T* alpha, const T* a, const int& lda,
                    T* b, const int& ldb);
};

// compute C = alpha * op(A) * op(B) + beta * C
template <typename T, typename Device> struct gemm_op {
  /// @brief C = alpha * op(A) * op(B) + beta * C
  ///
  /// Input Parameters
  /// \param transa : whether to transpose matrix A
  /// \param transb : whether to transpose matrix B
  /// \param m : first dimension of matrix mulplication
  /// \param n : second dimension of matrix mulplication
  /// \param k : third dimension of matrix mulplication
  /// \param alpha : input constant alpha
  /// \param a : input matrix A
  /// \param lda : leading dimention of A
  /// \param b : input matrix B
  /// \param ldb : leading dimention of A
  /// \param beta : input constant beta
  /// \param c : input matrix C
  /// \param ldc : leading dimention of C
  ///
  /// Output Parameters
  /// \param c : output matrix C
  void operator()(const char &transa, const char &transb,
                  const int &m, const int &n, const int &k, const T *alpha,
                  const T *a, const int &lda, const T *b, const int &ldb,
                  const T *beta, T *c, const int &ldc);
};

#if defined(__CUDA) || defined(__UT_USE_CUDA)
/// Multiply batches of column-major complex-double matrices on the GPU.
/// Strides count complex elements between batches; output batches are disjoint.
void gemm_strided_batched_gpu(char transa, char transb, int m, int n, int k,
                              const std::complex<double>& alpha, const std::complex<double>* a,
                              int lda, long long stride_a, const std::complex<double>* b,
                              int ldb, long long stride_b, const std::complex<double>& beta,
                              std::complex<double>* c, int ldc, long long stride_c, int batches);
#endif

#ifdef __DSP
// compute Y = alpha * op(A) * X + beta * Y on DSP Hardware
template <typename T, typename Device> struct gemv_op_mt {
  /// @brief Y = alpha * op(A) * X + beta * Y
  ///
  /// Input Parameters
  /// \param trans : whether to transpose matrix A
  /// \param m : row number of A
  /// \param n : column number of A
  /// \param alpha : input constant alpha
  /// \param A : input matrix A
  /// \param lda : leading dimension of A
  /// \param X : input vector X
  /// \param incx : increment of X
  /// \param beta : input constant beta
  /// \param Y : input vector Y
  /// \param incy : increment of Y
  ///
  /// Output Parameters
  /// \param Y : output vector Y
  void operator()(const char &trans, const int &m,
                  const int &n, const T *alpha, const T *A, const int &lda,
                  const T *X, const int &incx, const T *beta, T *Y,
                  const int &incy);
};

// compute C = alpha * op(A) * op(B) + beta * C on DSP Hardware
template <typename T, typename Device> struct gemm_op_mt {
  /// @brief C = alpha * op(A) * op(B) + beta * C
  ///
  /// Input Parameters
  /// \param transa : whether to transpose matrix A
  /// \param transb : whether to transpose matrix B
  /// \param m : first dimension of matrix mulplication
  /// \param n : second dimension of matrix mulplication
  /// \param k : third dimension of matrix mulplication
  /// \param alpha : input constant alpha
  /// \param a : input matrix A
  /// \param lda : leading dimention of A
  /// \param b : input matrix B
  /// \param ldb : leading dimention of A
  /// \param beta : input constant beta
  /// \param c : input matrix C
  /// \param ldc : leading dimention of C
  ///
  /// Output Parameters
  /// \param c : output matrix C
  void operator()(const char &transa, const char &transb,
                  const int &m, const int &n, const int &k, const T *alpha,
                  const T *a, const int &lda, const T *b, const int &ldb,
                  const T *beta, T *c, const int &ldc);
};
#endif

template <typename T, typename Device> struct matrixTranspose_op {
  /// @brief transpose the input matrix
  ///
  /// Input Parameters
  /// \param row : first dimension of matrix
  /// \param col : second dimension of matrix
  /// \param input_matrix : input matrix
  ///
  /// Output Parameters
  /// \param output_matrix : output matrix
  void operator()(const int &row, const int &col,
                  const T *input_matrix, T *output_matrix);
};

template <typename T, typename Device> struct matrixCopy {
  /// @brief copy matrix A to B, they can have different leading dimensions
  ///
  /// Input Parameters
  /// \param n1 : first dimension of matrix
  /// \param n2 : second dimension of matrix
  /// \param A : input matrix A
  /// \param LDA : leading dimension of A
  /// \param LDB : leading dimension of B
  ///
  /// Output Parameters
  /// \param B : output matrix B
  void operator()(const int& n1, const int& n2, const T* A, const int& LDA, T* B, const int& LDB);
};

template <typename T, typename Device>
struct matrix_mul_vector_op {
    using Real = typename GetTypeReal<T>::type;
  /// @brief a * b * beta by each column
  ///
  /// Input Parameters
  /// \param m : row number
  /// \param n : column number
  /// \param a : input matrix
  /// \param lda : leading dimension of matrix a
  /// \param b : input vector
  /// \param alpha : factor
  /// \param ldc : leading dimension of matrix c
  ///
  /// Output Parameters
  /// \param c : output matrix
  void operator()(const int &m, const int &n,
                  T *a,
                  const int &lda,
                  const Real *b,
                  const Real alpha,
                  T *c,
                  const int &ldc);
};

template <typename T, typename Device>
struct apply_eigenvalues_op {
    using Real = typename GetTypeReal<T>::type;

    void operator()(const Device *d, const int &nbase, const int &nbase_x, const int &notconv,
                    T *result, const T *vectors, const Real *eigenvalues);
};

template <typename T, typename Device>
struct precondition_op {
    using Real = typename GetTypeReal<T>::type;
    void operator()(const Device* d,
                   const int& dim,
                   T* psi_iter,
                   const int& nbase,
                   const int& notconv,
                   const Real* precondition,
                   const Real* eigenvalues);
};

template <typename T, typename Device>
struct normalize_op {
    using Real = typename GetTypeReal<T>::type;
    void operator()(const Device* d,
                   const int& dim,
                   T* psi_iter,
                   const int& nbase,
                   const int& notconv,
                   Real* psi_norm = nullptr);
};

template <typename T>
struct normalize_op<T, base_device::DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;
    void operator()(const base_device::DEVICE_GPU* d,
                   const int& dim,
                   T* psi_iter,
                   const int& nbase,
                   const int& notconv,
                   Real* psi_norm);
};

#if __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
// Partially specialize functor for base_device::GpuDevice.
template <typename T> struct dot_real_op<T, base_device::DEVICE_GPU> {
  using Real = typename GetTypeReal<T>::type;
  Real operator()(const int &dim,
                  const T *psi_L, const T *psi_R, const bool reduce = true);
};

// vector operator: result[i] = vector[i] / constant
template <typename T>
struct vector_mul_real_op<T, base_device::DEVICE_GPU>
{
  using Real = typename GetTypeReal<T>::type;
  void operator()(const int dim, T* result, const T* vector, const Real constant);
};

// vector operator: result[i] = vector1[i] * vector2[i]
template <typename T, typename Operand>
struct vector_mul_vector_op<T, base_device::DEVICE_GPU, Operand> {
  void operator()(const int& dim, T* result, const T* vector1, const Operand* vector2, const bool& add);
};

// vector operator: result[i] = vector[i] / constant
template <typename T> struct vector_div_constant_op<T, base_device::DEVICE_GPU> {
  using Real = typename GetTypeReal<T>::type;
  void operator()(const int& dim, T* result, const T* vector, const Real constant);
};

// vector operator: result[i] = vector1[i] / vector2[i]
template <typename T, typename Operand>
struct vector_div_vector_op<T, base_device::DEVICE_GPU, Operand> {
  void operator()(const int &dim, T *result,
                  const T *vector1, const Operand *vector2);
};

// vector operator: result[i] = vector1[i] * constant1 + vector2[i] * constant2
template <typename T, typename Scalar>
struct vector_add_vector_op<T, base_device::DEVICE_GPU, Scalar> {
  void operator()(const int &dim, T *result,
                  const T *vector1, const Scalar constant1, const T *vector2,
                  const Scalar constant2);
};

template <typename T> struct matrixCopy<T, base_device::DEVICE_GPU> {
    void operator()(const int& n1,
                    const int& n2,
                    const T* A, // input
                    const int& LDA,
                    T* B, // output
                    const int& LDB);
};

template <typename T> struct matrix_mul_vector_op<T, base_device::DEVICE_GPU> {
  using Real = typename GetTypeReal<T>::type;
  void operator()(const int &m, const int &n,
                  T *a,
                  const int &lda,
                  const Real *b,
                  const Real alpha,
                  T *c,
                  const int &ldc);
};

void createGpuBlasHandle();
void destoryBLAShandle();

// vector operator: result[i] = -lambda[i] * vector[i]
template <typename T> struct apply_eigenvalues_op<T, base_device::DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;

    void operator()(const base_device::DEVICE_GPU *d, const int &nbase, const int &nbase_x, const int &notconv,
                    T *result, const T *vectors, const Real *eigenvalues);
};

template <typename T>
struct precondition_op<T, base_device::DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;
    void operator()(const base_device::DEVICE_GPU* d,
                   const int& dim,
                   T* psi_iter,
                   const int& nbase,
                   const int& notconv,
                   const Real* precondition,
                   const Real* eigenvalues);
};

#endif // __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
} // namespace hsolver

#endif // MODULE_HSOLVER_MATH_KERNEL_H
