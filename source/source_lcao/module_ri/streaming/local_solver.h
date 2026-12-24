#ifndef ABACUS_RIRS_LOCAL_SOLVER_H
#define ABACUS_RIRS_LOCAL_SOLVER_H

#include "gpu.h"
#include <cusolverDn.h>
#include <string>

namespace rirs
{
// Local dense operations for a 1x1 grid or an independent Bloch transfer.
class LocalSolver
{
    cusolverDnHandle_t handle = nullptr;
    Buffer info;
    Buffer work;
#if CUDART_VERSION >= 11000
    cusolverDnParams_t params = nullptr;
    std::vector<char> host;

    void allocate(size_t device_bytes, size_t host_bytes)
    {
        const size_t elements = device_bytes / sizeof(double) + (device_bytes % sizeof(double) != 0);
        work.reserve(elements);
        host.resize(host_bytes);
    }
#endif

    static void check(cusolverStatus_t status, const char* operation)
    {
        if (status != CUSOLVER_STATUS_SUCCESS) throw std::runtime_error(operation);
    }

    void verify(cusolverStatus_t status, const char* operation)
    {
        check(status, operation);
        int code = -1;
        if (cudaMemcpy(&code, info.data, sizeof(code), cudaMemcpyDeviceToHost) != cudaSuccess || code)
            throw std::runtime_error(std::string(operation) + ", info=" + std::to_string(code));
    }

  public:
    LocalSolver()
    {
        info.reserve(1);
        check(cusolverDnCreate(&handle), "RI-RS cuSOLVER initialization");
#if CUDART_VERSION >= 11000
        const cusolverStatus_t status = cusolverDnCreateParams(&params);
        if (status != CUSOLVER_STATUS_SUCCESS) cusolverDnDestroy(handle);
        check(status, "RI-RS cuSOLVER parameters");
#endif
    }

    LocalSolver(const LocalSolver&) = delete;
    LocalSolver& operator=(const LocalSolver&) = delete;
    ~LocalSolver()
    {
#if CUDART_VERSION >= 11000
        cusolverDnDestroyParams(params);
#endif
        cusolverDnDestroy(handle);
    }

    // Factor the selected triangle in place, preserving the caller's convention.
    void factor(cublasFillMode_t triangle, int n, double* a, const char* diagnostic)
    {
        int* status = reinterpret_cast<int*>(info.data);
#if CUDART_VERSION >= 11010
        size_t device_bytes = 0;
        size_t host_bytes = 0;
        check(cusolverDnXpotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                         &device_bytes, &host_bytes), "RI-RS POTRF workspace");
        allocate(device_bytes, host_bytes);
        verify(cusolverDnXpotrf(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                work.data, device_bytes, host.data(), host_bytes, status), diagnostic);
#elif CUDART_VERSION >= 11000
        size_t bytes = 0;
        check(cusolverDnPotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F, &bytes),
              "RI-RS POTRF workspace");
        allocate(bytes, 0);
        verify(cusolverDnPotrf(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                               work.data, bytes, status), diagnostic);
#else
        int length = 0;
        check(cusolverDnDpotrf_bufferSize(handle, triangle, n, a, n, &length), "RI-RS POTRF workspace");
        if (length < 0) throw std::overflow_error("RI-RS POTRF requires a newer CUDA toolkit");
        work.reserve(length);
        verify(cusolverDnDpotrf(handle, triangle, n, a, n, work.data, length, status), diagnostic);
#endif
    }

    // Reuse the Cholesky factor for all right-hand sides.
    void solve(cublasFillMode_t triangle, int n, int columns, double* a, double* rhs)
    {
        int* status = reinterpret_cast<int*>(info.data);
#if CUDART_VERSION >= 11010
        verify(cusolverDnXpotrs(handle, params, triangle, n, columns, CUDA_R_64F, a, n,
                                CUDA_R_64F, rhs, n, status), "RI-RS POTRS");
#elif CUDART_VERSION >= 11000
        verify(cusolverDnPotrs(handle, params, triangle, n, columns, CUDA_R_64F, a, n,
                               CUDA_R_64F, rhs, n, status), "RI-RS POTRS");
#else
        verify(cusolverDnDpotrs(handle, triangle, n, columns, a, n, rhs, n, status), "RI-RS POTRS");
#endif
    }

    void factor(cublasFillMode_t triangle, int n, Complex* a, const char* diagnostic)
    {
        int* status = reinterpret_cast<int*>(info.data);
        cuDoubleComplex* matrix = reinterpret_cast<cuDoubleComplex*>(a);
        int length = 0;
        check(cusolverDnZpotrf_bufferSize(handle, triangle, n, matrix, n, &length), "RI-RS ZPOTRF workspace");
        if (length < 0) throw std::overflow_error("RI-RS ZPOTRF workspace overflow");
        const size_t words = size_t(length) * 2;
        work.reserve(words);
        cuDoubleComplex* scratch = reinterpret_cast<cuDoubleComplex*>(work.data);
        verify(cusolverDnZpotrf(handle, triangle, n, matrix, n, scratch, length, status), diagnostic);
    }

    void solve(cublasFillMode_t triangle, int n, int columns, Complex* a, Complex* rhs)
    {
        int* status = reinterpret_cast<int*>(info.data);
        cuDoubleComplex* matrix = reinterpret_cast<cuDoubleComplex*>(a);
        cuDoubleComplex* b = reinterpret_cast<cuDoubleComplex*>(rhs);
        verify(cusolverDnZpotrs(handle, triangle, n, columns, matrix, n, b, n, status), "RI-RS ZPOTRS");
    }

    // Diagonalize the doubled real representation of a Bloch metric.
    void diagonalize(int n, double* a, double* eigenvalues)
    {
        int* status = reinterpret_cast<int*>(info.data);
        const cublasFillMode_t upper = CUBLAS_FILL_MODE_UPPER;
        const cusolverEigMode_t vectors = CUSOLVER_EIG_MODE_VECTOR;
#if CUDART_VERSION >= 11010
        size_t device_bytes = 0;
        size_t host_bytes = 0;
        check(cusolverDnXsyevd_bufferSize(handle, params, vectors, upper, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                         eigenvalues, CUDA_R_64F, &device_bytes, &host_bytes), "RI-RS SYEVD workspace");
        allocate(device_bytes, host_bytes);
        verify(cusolverDnXsyevd(handle, params, vectors, upper, n, CUDA_R_64F, a, n, CUDA_R_64F, eigenvalues,
                                CUDA_R_64F, work.data, device_bytes, host.data(), host_bytes, status), "RI-RS SYEVD");
#elif CUDART_VERSION >= 11000
        size_t bytes = 0;
        check(cusolverDnSyevd_bufferSize(handle, params, vectors, upper, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                        eigenvalues, CUDA_R_64F, &bytes), "RI-RS SYEVD workspace");
        allocate(bytes, 0);
        verify(cusolverDnSyevd(handle, params, vectors, upper, n, CUDA_R_64F, a, n, CUDA_R_64F, eigenvalues,
                               CUDA_R_64F, work.data, bytes, status), "RI-RS SYEVD");
#else
        // Only the queried workspace count is LP64. It is not the matrix area.
        int length = 0;
        check(cusolverDnDsyevd_bufferSize(handle, vectors, upper, n, a, n, eigenvalues, &length), "RI-RS SYEVD workspace");
        if (length < 0) throw std::overflow_error("RI-RS SYEVD invalid workspace");
        work.reserve(length);
        verify(cusolverDnDsyevd(handle, vectors, upper, n, a, n, eigenvalues, work.data, length, status), "RI-RS SYEVD");
#endif
    }
};
} // namespace rirs
#endif
