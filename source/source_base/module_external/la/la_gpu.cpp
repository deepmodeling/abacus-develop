// LaConnector kind gpu: the GPU vendor libraries on a 1 x 1 grid, where the
// local block is the whole matrix (leading dimension lld). It calls the
// container wrappers of cuBLAS / cuSOLVER (CUDA) or hipBLAS / hipSOLVER
// (ROCm); work runs on the default stream of the device ABACUS bound to the
// process. Scratch comes from the backend workspace.

#include "source_base/module_external/la/la_kinds.h"

#if defined(__MPI) && (defined(__CUDA) || defined(__ROCM))
#include "source_base/module_device/gpu_runtime.h"
#include "source_base/module_external/la/la_backend_impl.h"
#include "source_base/module_external/la/la_gpu_kernels.h"

#if defined(__CUDA)
#include <base/third_party/cublas.h>
#include <base/third_party/cusolver.h>
#else
#include <base/third_party/hipblas.h>
#include <base/third_party/hipsolver.h>
#endif

#include <algorithm>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace ModuleBase
{

namespace
{
#if defined(__CUDA)
namespace gpu_blas = container::cuBlasConnector;
namespace gpu_solver = container::cuSolverConnector;
#else
namespace gpu_blas = container::hipBlasConnector;
namespace gpu_solver = container::hipSolverConnector;
#endif

//! Block size of the blocked phegst.
const int hegst_block = 128;

la_detail::GpuBlasHandle& blas(const LaDesc& d)
{
    return d.backend->impl().blas;
}

la_detail::GpuSolverHandle& solver(const LaDesc& d)
{
    return d.backend->impl().solver;
}

// Address of element (i, j), zero-based, of a matrix with leading dimension ld.
template <typename T>
T* at(T* A, const int ld, const int i, const int j)
{
    return A + (static_cast<std::size_t>(j) * ld + i);
}

void check(const gpuError_t status, const char* what)
{
    if (status != gpuSuccess)
    {
        throw std::runtime_error(std::string("LaConnector (gpu): ") + what + " failed: " + gpuGetErrorString(status));
    }
}

// Device scratch of one solver call in the backend workspace: the info word,
// lwork elements of T and values reals.
template <typename T>
struct Scratch
{
    using Real = typename GetTypeReal<T>::type;
    int* info = nullptr;
    T* work = nullptr;
    Real* values = nullptr;

    Scratch(const LaDesc& d, const int lwork, const int values_count)
    {
        const std::size_t info_bytes = la_detail::aligned(sizeof(int));
        const std::size_t values_bytes = la_detail::aligned(static_cast<std::size_t>(values_count) * sizeof(Real));
        const std::size_t work_bytes = la_detail::aligned(static_cast<std::size_t>(std::max(lwork, 1)) * sizeof(T));
        char* base = static_cast<char*>(la_detail::workspace(d.backend, info_bytes + values_bytes + work_bytes));
        info = reinterpret_cast<int*>(base);
        values = reinterpret_cast<Real*>(base + info_bytes);
        work = reinterpret_cast<T*>(base + info_bytes + values_bytes);
    }

    // The info word on the host; waits for the solver.
    int host_info(const LaDesc& d) const
    {
        int value = 0;
        la_detail::copy_to_host(d.backend, LaKind::gpu, &value, info, sizeof(int));
        return value;
    }
};

// Copy the first cols columns (rows each) of src to dst, both on the device.
template <typename T>
void copy_columns(const T* src, const int lds, T* dst, const int ldd, const int rows, const int cols)
{
    if (rows == 0 || cols == 0 || src == dst)
    {
        return;
    }
    check(gpuMemcpy2D(dst, static_cast<std::size_t>(ldd) * sizeof(T), src, static_cast<std::size_t>(lds) * sizeof(T),
                      static_cast<std::size_t>(rows) * sizeof(T), static_cast<std::size_t>(cols),
                      gpuMemcpyDeviceToDevice),
          "gpuMemcpy2D");
}
} // namespace

template <typename T>
void LaGpu<T>::pgemm(char transa, char transb, int m, int n, int k, const T& alpha, const T* A, int ia, int ja,
                     const LaDesc& descA, const T* B, int ib, int jb, const LaDesc& descB, const T& beta, T* C,
                     int ic, int jc, const LaDesc& descC)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    gpu_blas::gemm(blas(descC), transa, transb, m, n, k, alpha, at(A, descA.lld(), ia - 1, ja - 1), descA.lld(),
                   at(B, descB.lld(), ib - 1, jb - 1), descB.lld(), beta, at(C, descC.lld(), ic - 1, jc - 1),
                   descC.lld());
}

template <typename T>
void LaGpu<T>::pgeadd(char trans, int m, int n, const T& alpha, const T* A, int ia, int ja, const LaDesc& descA,
                      const T& beta, T* C, int ic, int jc, const LaDesc& descC)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    gpu_blas::geam(blas(descC), trans, m, n, alpha, at(A, descA.lld(), ia - 1, ja - 1), descA.lld(), beta,
                   at(C, descC.lld(), ic - 1, jc - 1), descC.lld());
}

template <typename T>
void LaGpu<T>::pdam(int n, const T& alpha, T* A, const LaDesc& descA)
{
    la_gpu_kernels::add_diagonal(n, alpha, A, descA.lld());
}

template <typename T>
void LaGpu<T>::pdgmm(char side, int m, int n, const T* A, const LaDesc& descA, const Real* x, T* C,
                     const LaDesc& descC)
{
    const std::size_t length = static_cast<std::size_t>(side == 'L' ? m : n);
    Real* diagonal = static_cast<Real*>(la_detail::workspace(descC.backend, std::max<std::size_t>(length, 1) * sizeof(Real)));
    la_detail::copy_from_host(descC.backend, LaKind::gpu, diagonal, x, length * sizeof(Real));
    la_gpu_kernels::scale_diagonal(side, m, n, A, descA.lld(), diagonal, C, descC.lld());
}

template <typename T>
void LaGpu<T>::ptrtrs(char side, char uplo, char trans, char diag, int m, int n, const T* A, const LaDesc& descA,
                      T* B, const LaDesc& descB)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    gpu_blas::trsm(blas(descB), side, uplo, trans, diag, m, n, T(1.0), A, descA.lld(), B, descB.lld());
}

template <typename T>
int LaGpu<T>::pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv)
{
    if (m == 0 || n == 0)
    {
        return 0;
    }
    const int lwork = gpu_solver::getrf_buffer_size(solver(descA), m, n, A, descA.lld());
    const Scratch<T> scratch(descA, lwork, 0);
    gpu_solver::getrf(solver(descA), m, n, A, descA.lld(), scratch.work, ipiv, scratch.info);
    return scratch.host_info(descA);
}

template <typename T>
void LaGpu<T>::pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B,
                      const LaDesc& descB)
{
    if (n == 0 || nrhs == 0)
    {
        return;
    }
    // The arguments are checked, so info is not read back.
    const Scratch<T> scratch(descB, 0, 0);
    gpu_solver::getrs(solver(descB), trans, n, nrhs, A, descA.lld(), ipiv, B, descB.lld(), scratch.info);
}

template <typename T>
int LaGpu<T>::ppotrf(char uplo, int n, T* A, const LaDesc& descA)
{
    if (n == 0)
    {
        return 0;
    }
    const int lwork = gpu_solver::potrf_buffer_size(solver(descA), uplo, n, A, descA.lld());
    const Scratch<T> scratch(descA, lwork, 0);
    gpu_solver::potrf(solver(descA), uplo, n, A, descA.lld(), scratch.work, lwork, scratch.info);
    return scratch.host_info(descA);
}

template <typename T>
void LaGpu<T>::ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB)
{
    if (n == 0 || nrhs == 0)
    {
        return;
    }
    // The arguments are checked, so info is not read back.
    const Scratch<T> scratch(descB, 0, 0);
    gpu_solver::potrs(solver(descB), uplo, n, nrhs, A, descA.lld(), B, descB.lld(), scratch.info);
}

template <typename T>
void LaGpu<T>::phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB)
{
    // The blocked algorithm of LAPACK xHEGST (itype 1). The vendor libraries
    // have no hegst; each diagonal block is reduced with two triangular
    // solves on its completed Hermitian block.
    la_detail::GpuBlasHandle& h = blas(descA);
    const int lda = descA.lld();
    const int ldb = descB.lld();
    const T one(1.0);
    const T minus_one(-1.0);
    const T minus_half(-0.5);
    const bool upper = (uplo == 'U');
    for (int k = 0; k < n; k += hegst_block)
    {
        const int kb = std::min(n - k, hegst_block);
        const int rest = n - k - kb;
        T* a11 = at(A, lda, k, k);
        const T* b11 = at(factor, ldb, k, k);
        la_gpu_kernels::complete_hermitian(uplo, kb, a11, lda);
        if (upper)
        {
            // A11 = U11^-H A11 U11^-1
            gpu_blas::trsm(h, 'L', 'U', 'C', 'N', kb, kb, one, b11, ldb, a11, lda);
            gpu_blas::trsm(h, 'R', 'U', 'N', 'N', kb, kb, one, b11, ldb, a11, lda);
            if (rest == 0)
            {
                continue;
            }
            T* a12 = at(A, lda, k, k + kb);
            const T* b12 = at(factor, ldb, k, k + kb);
            T* a22 = at(A, lda, k + kb, k + kb);
            const T* b22 = at(factor, ldb, k + kb, k + kb);
            gpu_blas::trsm(h, 'L', 'U', 'C', 'N', kb, rest, one, b11, ldb, a12, lda);
            gpu_blas::hemm(h, 'L', 'U', kb, rest, minus_half, a11, lda, b12, ldb, one, a12, lda);
            gpu_blas::her2k(h, 'U', 'C', rest, kb, minus_one, a12, lda, b12, ldb, 1.0, a22, lda);
            gpu_blas::hemm(h, 'L', 'U', kb, rest, minus_half, a11, lda, b12, ldb, one, a12, lda);
            gpu_blas::trsm(h, 'R', 'U', 'N', 'N', kb, rest, one, b22, ldb, a12, lda);
        }
        else
        {
            // A11 = L11^-1 A11 L11^-H
            gpu_blas::trsm(h, 'L', 'L', 'N', 'N', kb, kb, one, b11, ldb, a11, lda);
            gpu_blas::trsm(h, 'R', 'L', 'C', 'N', kb, kb, one, b11, ldb, a11, lda);
            if (rest == 0)
            {
                continue;
            }
            T* a21 = at(A, lda, k + kb, k);
            const T* b21 = at(factor, ldb, k + kb, k);
            T* a22 = at(A, lda, k + kb, k + kb);
            const T* b22 = at(factor, ldb, k + kb, k + kb);
            gpu_blas::trsm(h, 'R', 'L', 'C', 'N', rest, kb, one, b11, ldb, a21, lda);
            gpu_blas::hemm(h, 'R', 'L', rest, kb, minus_half, a11, lda, b21, ldb, one, a21, lda);
            gpu_blas::her2k(h, 'L', 'N', rest, kb, minus_one, a21, lda, b21, ldb, 1.0, a22, lda);
            gpu_blas::hemm(h, 'R', 'L', rest, kb, minus_half, a11, lda, b21, ldb, one, a21, lda);
            gpu_blas::trsm(h, 'L', 'L', 'N', 'N', rest, kb, one, b22, ldb, a21, lda);
        }
    }
}

template <typename T>
int LaGpu<T>::pheevd(char uplo, int n, int nev, T* A, const LaDesc& descA, Real* w, T* Z, const LaDesc& descZ)
{
    if (n == 0 || nev == 0)
    {
        return 0;
    }
    // Only the nev lowest eigenpairs: the back-transformation is nev wide.
    const Scratch<T> query(descA, 0, n);
    const int lwork = gpu_solver::heevdx_buffer_size(solver(descA), uplo, n, A, descA.lld(), 1, nev, query.values);
    const Scratch<T> scratch(descA, lwork, n);
    gpu_solver::heevdx(solver(descA), uplo, n, A, descA.lld(), 1, nev, scratch.values, scratch.work, lwork,
                       scratch.info);
    const int info = scratch.host_info(descA);
    if (info == 0)
    {
        la_detail::copy_to_host(descA.backend, LaKind::gpu, w, scratch.values, static_cast<std::size_t>(nev) * sizeof(Real));
        copy_columns(A, descA.lld(), Z, descZ.lld(), n, nev);
    }
    return info;
}

template <typename T>
int LaGpu<T>::phegvd(char uplo, int n, int nev, T* A, const LaDesc& descA, T* B, const LaDesc& descB, Real* w, T* Z,
                     const LaDesc& descZ)
{
    if (n == 0)
    {
        return 0;
    }
    if (nev == 0)
    {
        // No eigenpairs, but B still becomes its factor.
        const int info = ppotrf(uplo, n, B, descB);
        return info == 0 ? 0 : n + info;
    }
    const Scratch<T> query(descA, 0, n);
    const int lwork = gpu_solver::hegvdx_buffer_size(solver(descA), uplo, n, A, descA.lld(), B, descB.lld(), 1, nev,
                                                     query.values);
    const Scratch<T> scratch(descA, lwork, n);
    gpu_solver::hegvdx(solver(descA), uplo, n, A, descA.lld(), B, descB.lld(), 1, nev, scratch.values, scratch.work,
                       lwork, scratch.info);
    const int info = scratch.host_info(descA);
    if (info == 0)
    {
        la_detail::copy_to_host(descA.backend, LaKind::gpu, w, scratch.values, static_cast<std::size_t>(nev) * sizeof(Real));
        copy_columns(A, descA.lld(), Z, descZ.lld(), n, nev);
    }
    return info;
}

template struct LaGpu<double>;
template struct LaGpu<std::complex<double>>;

} // namespace ModuleBase

#endif // __MPI && (__CUDA || __ROCM)
