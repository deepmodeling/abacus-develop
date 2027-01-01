#ifndef ABACUS_RIRS_CUDA_LOCAL_EXX_SOLVER_H
#define ABACUS_RIRS_CUDA_LOCAL_EXX_SOLVER_H

// cuSOLVER Cholesky factorization and solves for the local RI-RS exchange fit.
#include "rirs_cuda_backend.h"
#include <cusolverDn.h>

namespace rirs
{
/// Cholesky factorization and solves for one local interpolation domain.
class GramCholesky
{
    cusolverDnHandle_t handle = nullptr;
    CudaBuffer<int> info;
    Buffer gpu_work;
#if CUDART_VERSION >= 11000
    cusolverDnParams_t params = nullptr;
    std::vector<char> host_work;

    void alloc_work(size_t device_bytes, size_t host_bytes)
    {
        const size_t elements = device_bytes / sizeof(double) + (device_bytes % sizeof(double) != 0);
        gpu_work.reserve(elements);
        host_work.resize(host_bytes);
    }
#endif

    static void check_solver(cusolverStatus_t status, const char* operation)
    {
        if (status != CUSOLVER_STATUS_SUCCESS) throw std::runtime_error(operation);
    }

    void check_info(cusolverStatus_t status, const char* operation)
    {
        check_solver(status, operation);
        int code = -1;
        const cudaError_t copied = cudaMemcpy(&code, info.ptr, sizeof(code), cudaMemcpyDeviceToHost);
        if (copied != cudaSuccess || code)
        {
            const std::string msg = std::string(operation) + ", info=" + std::to_string(code);
            throw std::runtime_error(msg);
        }
    }

  public:
    GramCholesky()
    {
        constexpr size_t info_count = 1;
        info.reserve(info_count);
        const cusolverStatus_t created = cusolverDnCreate(&handle);
        check_solver(created, "RI-RS cuSOLVER initialization");
#if CUDART_VERSION >= 11000
        const cusolverStatus_t status = cusolverDnCreateParams(&params);
        if (status != CUSOLVER_STATUS_SUCCESS) cusolverDnDestroy(handle);
        check_solver(status, "RI-RS cuSOLVER parameters");
#endif
    }

    GramCholesky(const GramCholesky&) = delete;
    GramCholesky& operator=(const GramCholesky&) = delete;
    ~GramCholesky()
    {
#if CUDART_VERSION >= 11000
        cusolverDnDestroyParams(params);
#endif
        cusolverDnDestroy(handle);
    }
    void factor_gram(cublasFillMode_t triangle, int n, double* gram, const char* diagnostic)
    {
#if CUDART_VERSION >= 11010
        size_t device_bytes = 0;
        size_t host_bytes = 0;
        const cusolverStatus_t query = cusolverDnXpotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, gram, n, CUDA_R_64F,
            &device_bytes, &host_bytes);
        check_solver(query, "RI-RS POTRF workspace");
        alloc_work(device_bytes, host_bytes);
        char* host_ptr = host_work.data();
        const cusolverStatus_t status = cusolverDnXpotrf(handle, params, triangle, n, CUDA_R_64F, gram, n, CUDA_R_64F,
            gpu_work.ptr, device_bytes, host_ptr, host_bytes, info.ptr);
        check_info(status, diagnostic);
#elif CUDART_VERSION >= 11000
        size_t bytes = 0;
        const cusolverStatus_t query = cusolverDnPotrf_bufferSize(handle, params, triangle, n, CUDA_R_64F, gram, n, CUDA_R_64F, &bytes);
        check_solver(query, "RI-RS POTRF workspace");
        constexpr size_t host_bytes = 0;
        alloc_work(bytes, host_bytes);
        const cusolverStatus_t status = cusolverDnPotrf(handle, params, triangle, n, CUDA_R_64F, gram, n, CUDA_R_64F,
            gpu_work.ptr, bytes, info.ptr);
        check_info(status, diagnostic);
#else
        int length = 0;
        const cusolverStatus_t query = cusolverDnDpotrf_bufferSize(handle, triangle, n, gram, n, &length);
        check_solver(query, "RI-RS POTRF workspace");
        if (length < 0) throw std::overflow_error("RI-RS POTRF requires a newer CUDA toolkit");
        gpu_work.reserve(length);
        const cusolverStatus_t status = cusolverDnDpotrf(handle, triangle, n, gram, n, gpu_work.ptr, length, info.ptr);
        check_info(status, diagnostic);
#endif
    }

    // Reuse the Cholesky factor for all right-hand sides.
    void solve_gram(cublasFillMode_t triangle, int n, int columns, double* gram, double* rhs)
    {
#if CUDART_VERSION >= 11010
        const cusolverStatus_t status = cusolverDnXpotrs(handle, params, triangle, n, columns, CUDA_R_64F, gram, n,
            CUDA_R_64F, rhs, n, info.ptr);
        check_info(status, "RI-RS POTRS");
#elif CUDART_VERSION >= 11000
        const cusolverStatus_t status = cusolverDnPotrs(handle, params, triangle, n, columns, CUDA_R_64F, gram, n,
            CUDA_R_64F, rhs, n, info.ptr);
        check_info(status, "RI-RS POTRS");
#else
        const cusolverStatus_t status = cusolverDnDpotrs(handle, triangle, n, columns, gram, n, rhs, n, info.ptr);
        check_info(status, "RI-RS POTRS");
#endif
    }

};
}
#endif
