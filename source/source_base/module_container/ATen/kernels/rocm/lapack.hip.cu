#include <memory>
#include <vector>
#include <ATen/kernels/lapack.h>
#include <base/third_party/lapack.h>

#include <hip/hip_runtime.h>
#include <thrust/complex.h>
#include <hipsolver/hipsolver.h>

namespace container {
namespace kernels {


static hipsolverHandle_t hipsolver_handle = nullptr;

void createGpuSolverHandle() {
    if (hipsolver_handle == nullptr) {
        hipsolverErrcheck(hipsolverCreate(&hipsolver_handle));
    }
}

void destroyGpuSolverHandle() {
    if (hipsolver_handle != nullptr) {
        hipsolverErrcheck(hipsolverDestroy(hipsolver_handle));
        hipsolver_handle = nullptr;
    }
}

template <typename T>
__global__ void set_matrix_kernel(
    const char uplo,
    T* A,
    const int dim)
{
    int bid = blockIdx.x;
    int tid = threadIdx.x;

    for (int ii = tid; ii < bid + 1; ii += THREADS_PER_BLOCK) {
        if (uplo == 'L') {
            A[ii * dim + bid + 1] = static_cast<T>(0);
        }
        else {
            A[(bid + 1) * dim + ii] = static_cast<T>(0);
        }
    }
}

template <typename T>
struct set_matrix<T, DEVICE_GPU> {
    using Type = typename GetTypeThrust<T>::type;
    void operator() (
        const char& uplo,
        T* A,
        const int& dim)
    {
        set_matrix_kernel<Type><<<dim - 1, THREADS_PER_BLOCK>>>(
            uplo, reinterpret_cast<Type*>(A), dim);
    }
};

template <typename T>
struct lapack_trtri<T, DEVICE_GPU> {
    void operator()(
        const char& uplo,
        const char& diag,
        const int& dim,
        T* Mat,
        const int& lda)
    {
        // TODO: trtri is not implemented in this method yet
        // Cause the trtri in cuSolver is not stable for ABACUS!
        // hipSolverConnector::trtri(hipsolver_handle, uplo, diag, dim, Mat, lda);
        // hipSolverConnector::potri(hipsolver_handle, uplo, diag, dim, Mat, lda);
        std::vector<T> H_Mat(dim * dim, static_cast<T>(0.0));
        hipMemcpy(H_Mat.data(), Mat, sizeof(T) * H_Mat.size(), hipMemcpyDeviceToHost);
        lapack_trtri<T, DEVICE_CPU>()(uplo, diag, dim, H_Mat.data(), lda);
        hipMemcpy(Mat, H_Mat.data(), sizeof(T) * H_Mat.size(), hipMemcpyHostToDevice);
    }
};

template <typename T>
struct lapack_potrf<T, DEVICE_GPU> {
    void operator()(
        const char& uplo,
        const int& dim,
        T* Mat,
        const int& lda)
    {
        // hipSolverConnector::potrf(hipsolver_handle, uplo, dim, Mat, dim);
        std::vector<T> H_Mat(dim * dim, static_cast<T>(0.0));
        hipMemcpy(H_Mat.data(), Mat, sizeof(T) * H_Mat.size(), hipMemcpyDeviceToHost);
        lapack_potrf<T, DEVICE_CPU>()(uplo, dim, H_Mat.data(), lda);
        hipMemcpy(Mat, H_Mat.data(), sizeof(T) * H_Mat.size(), hipMemcpyHostToDevice);
    }
};

template <typename T>
struct lapack_heevd<T, DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;
    void operator()(
        const int dim,
        T* Mat,
        const int lda,
        Real* eigen_val)
    {
        std::vector<T> host_mat(static_cast<size_t>(lda) * dim);
        std::vector<Real> host_eigenvalues(dim);
        const size_t matrix_bytes = sizeof(T) * host_mat.size();
        const size_t eigenvalue_bytes = sizeof(Real) * host_eigenvalues.size();
        hipErrcheck(hipMemcpy(host_mat.data(), Mat, matrix_bytes, hipMemcpyDeviceToHost));
        lapack_heevd<T, DEVICE_CPU>()(dim, host_mat.data(), lda, host_eigenvalues.data());
        hipErrcheck(hipMemcpy(Mat, host_mat.data(), matrix_bytes, hipMemcpyHostToDevice));
        hipErrcheck(hipMemcpy(eigen_val, host_eigenvalues.data(), eigenvalue_bytes, hipMemcpyHostToDevice));
    }
};

template <typename T>
struct lapack_heevx<T, DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;
    void operator()(const int n, const int lda, const T* mat, const int neig, Real* eigenvalues, T* eigenvectors)
    {
        std::vector<T> host_mat(static_cast<size_t>(lda) * n);
        std::vector<Real> host_eigenvalues(n);
        std::vector<T> host_eigenvectors(static_cast<size_t>(lda) * neig);
        const size_t matrix_bytes = sizeof(T) * host_mat.size();
        const size_t eigenvalue_bytes = sizeof(Real) * neig;
        const size_t eigenvector_bytes = sizeof(T) * host_eigenvectors.size();
        hipErrcheck(hipMemcpy(host_mat.data(), mat, matrix_bytes, hipMemcpyDeviceToHost));
        lapack_heevx<T, DEVICE_CPU>()(n, lda, host_mat.data(), neig, host_eigenvalues.data(), host_eigenvectors.data());
        hipErrcheck(hipMemcpy(eigenvalues, host_eigenvalues.data(), eigenvalue_bytes, hipMemcpyHostToDevice));
        hipErrcheck(hipMemcpy(eigenvectors, host_eigenvectors.data(), eigenvector_bytes, hipMemcpyHostToDevice));
    }
};

template <typename T>
struct lapack_hegvd<T, DEVICE_GPU> {
    using Real = typename GetTypeReal<T>::type;
    struct HipDeleter
    {
        void operator()(void* ptr) const noexcept
        {
            hipFree(ptr);
        }
    };

    void operator()(
        const int dim,
        const int lda,
        T* Mat_A,
        T* Mat_B,
        Real* eigen_val,
        T *eigen_vec)
    {
        const int itype = 1;
        const char jobz = 'V';
        const char uplo = 'U';
        const size_t matrix_elements = static_cast<size_t>(dim) * lda;
        const size_t matrix_bytes = sizeof(T) * matrix_elements;

        // Davidson reuses the leading block of A when expanding the subspace.
        if (eigen_vec != Mat_A)
        {
            const hipError_t copy_a = hipMemcpy(eigen_vec, Mat_A, matrix_bytes, hipMemcpyDeviceToDevice);
            hipErrcheck(copy_a);
        }

        // hipSOLVER overwrites B during Cholesky factorization.
        T* b_work = nullptr;
        const hipError_t allocation = hipMalloc(&b_work, matrix_bytes);
        hipErrcheck(allocation);
        const std::unique_ptr<T, HipDeleter> b_backup(b_work);
        const hipError_t copy_b = hipMemcpy(b_work, Mat_B, matrix_bytes, hipMemcpyDeviceToDevice);
        hipErrcheck(copy_b);
        hipSolverConnector::hegvd(hipsolver_handle, itype, jobz, uplo, dim, eigen_vec, lda, b_work, lda, eigen_val);
    }
};

template struct set_matrix<float,  DEVICE_GPU>;
template struct set_matrix<double, DEVICE_GPU>;
template struct set_matrix<std::complex<float>,  DEVICE_GPU>;
template struct set_matrix<std::complex<double>, DEVICE_GPU>;

template struct lapack_trtri<float,  DEVICE_GPU>;
template struct lapack_trtri<double, DEVICE_GPU>;
template struct lapack_trtri<std::complex<float>,  DEVICE_GPU>;
template struct lapack_trtri<std::complex<double>, DEVICE_GPU>;

template struct lapack_potrf<float,  DEVICE_GPU>;
template struct lapack_potrf<double, DEVICE_GPU>;
template struct lapack_potrf<std::complex<float>,  DEVICE_GPU>;
template struct lapack_potrf<std::complex<double>, DEVICE_GPU>;

template struct lapack_heevd<float,  DEVICE_GPU>;
template struct lapack_heevd<double, DEVICE_GPU>;
template struct lapack_heevd<std::complex<float>,  DEVICE_GPU>;
template struct lapack_heevd<std::complex<double>, DEVICE_GPU>;

template struct lapack_heevx<float, DEVICE_GPU>;
template struct lapack_heevx<double, DEVICE_GPU>;
template struct lapack_heevx<std::complex<float>, DEVICE_GPU>;
template struct lapack_heevx<std::complex<double>, DEVICE_GPU>;

template struct lapack_hegvd<float,  DEVICE_GPU>;
template struct lapack_hegvd<double, DEVICE_GPU>;
template struct lapack_hegvd<std::complex<float>,  DEVICE_GPU>;
template struct lapack_hegvd<std::complex<double>, DEVICE_GPU>;

} // namespace kernels
} // namespace container
