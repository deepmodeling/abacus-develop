#ifndef ABACUS_RIRS_CUDA_LOCAL_EXX_SOLVER_H
#define ABACUS_RIRS_CUDA_LOCAL_EXX_SOLVER_H

// cuSOLVER Cholesky factorization and solves for the local RI-RS exchange fit.
#include "rirs_cuda_backend.h"
#include <cusolverDn.h>

namespace rirs
{
/// Cholesky factorization and solves for one local interpolation domain.
class LocalSolver
{
    cusolverDnHandle_t handle = nullptr;
    DeviceBuffer<int> info;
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
    void factor(cublasFillMode_t triangle, int n, double* a, const char* diagnostic)
    {
#if CUDART_VERSION >= 11010
        size_t device_bytes = 0;
        size_t host_bytes = 0;
        check(cusolverDnXpotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                         &device_bytes, &host_bytes), "RI-RS POTRF workspace");
        allocate(device_bytes, host_bytes);
        verify(cusolverDnXpotrf(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                                work.data, device_bytes, host.data(), host_bytes, info.data), diagnostic);
#elif CUDART_VERSION >= 11000
        size_t bytes = 0;
        check(cusolverDnPotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F, &bytes),
              "RI-RS POTRF workspace");
        allocate(bytes, 0);
        verify(cusolverDnPotrf(handle, params, triangle, n, CUDA_R_64F, a, n, CUDA_R_64F,
                               work.data, bytes, info.data), diagnostic);
#else
        int length = 0;
        check(cusolverDnDpotrf_bufferSize(handle, triangle, n, a, n, &length), "RI-RS POTRF workspace");
        if (length < 0) throw std::overflow_error("RI-RS POTRF requires a newer CUDA toolkit");
        work.reserve(length);
        verify(cusolverDnDpotrf(handle, triangle, n, a, n, work.data, length, info.data), diagnostic);
#endif
    }

    // Reuse the Cholesky factor for all right-hand sides.
    void solve(cublasFillMode_t triangle, int n, int columns, double* a, double* rhs)
    {
#if CUDART_VERSION >= 11010
        verify(cusolverDnXpotrs(handle, params, triangle, n, columns, CUDA_R_64F, a, n,
                                CUDA_R_64F, rhs, n, info.data), "RI-RS POTRS");
#elif CUDART_VERSION >= 11000
        verify(cusolverDnPotrs(handle, params, triangle, n, columns, CUDA_R_64F, a, n,
                               CUDA_R_64F, rhs, n, info.data), "RI-RS POTRS");
#else
        verify(cusolverDnDpotrs(handle, triangle, n, columns, a, n, rhs, n, info.data), "RI-RS POTRS");
#endif
    }

};
}
#endif
