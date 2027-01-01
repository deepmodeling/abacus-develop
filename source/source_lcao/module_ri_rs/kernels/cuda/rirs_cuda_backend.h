#ifndef ABACUS_RIRS_CUDA_BACKEND_H
#define ABACUS_RIRS_CUDA_BACKEND_H

// Device buffers, data transfers and cuBLAS operations for the RI-RS CUDA backend.
#include "../../sparse_ao.h"
#include "source_base/module_device/memory_op.h"
#include <cuda_runtime.h>
#include <cublas_v2.h>

namespace rirs
{
/// Own one growable CUDA allocation. Shrinking a tile retains its capacity.
template<class T>
struct CudaBuffer
{
    T* ptr = nullptr;
    size_t capacity = 0;
    CudaBuffer() = default;
    CudaBuffer(const CudaBuffer&) = delete;
    CudaBuffer& operator=(const CudaBuffer&) = delete;
    ~CudaBuffer() { clear(); }

    void clear()
    {
        if (ptr) base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(ptr);
        ptr = nullptr;
        capacity = 0;
    }

    void reserve(size_t count)
    {
        if (count <= capacity) return;
        checked_product(count, sizeof(T));
        base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(ptr, count);
        capacity = count;
    }

    void load(const std::vector<T>& host)
    {
        if (host.empty()) return;
        const size_t count = host.size();
        reserve(count);
        const T* source = host.data();
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            ptr, source, count);
    }

    void zero(size_t count)
    {
        if (!count) return;
        reserve(count);
        constexpr int zero_bits = 0;
        base_device::memory::set_memory_op<T, base_device::DEVICE_GPU>()(ptr, zero_bits, count);
    }
};
using Buffer = CudaBuffer<double>;

/// The ABACUS device allocator is instantiated for arithmetic types.
template<class T>
T* upload_records(Buffer& buffer, const std::vector<T>& records)
{
    static_assert(sizeof(T)%sizeof(double) == 0, "Unaligned CUDA record");
    const size_t bytes = sizeof(T)*records.size();
    const size_t elems = bytes / sizeof(double);
    buffer.reserve(elems);
    if (bytes)
    {
        const T* host_ptr = records.data();
        const cudaError_t status = cudaMemcpy(buffer.ptr, host_ptr, bytes, cudaMemcpyHostToDevice);
        if (status != cudaSuccess) throw std::runtime_error("RI-RS record upload failed");
    }
    return reinterpret_cast<T*>(buffer.ptr);
}

/// Own a cuBLAS handle for the lifetime of a quadrature workspace.
struct BlasHandle
{
    cublasHandle_t handle = nullptr;
    BlasHandle()
    {
        if (cublasCreate(&handle) != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    }
    BlasHandle(const BlasHandle&) = delete;
    BlasHandle& operator=(const BlasHandle&) = delete;
    ~BlasHandle() { cublasDestroy(handle); }
};

/// Multiply the real Gamma density and interpolation panels on the device.
class GpuGemm : private BlasHandle
{
    Buffer lhs_buf;
    Buffer rhs_buf;
    Buffer prod_buf;

  public:
    void clear()
    {
        lhs_buf.clear();
        rhs_buf.clear();
        prod_buf.clear();
    }

    RealArray multiply(int m, int n, int k, const RealArray& left, const RealArray& right)
    {
        constexpr bool trans_right = false;
        return multiply(m, n, k, left, right, trans_right);
    }
    RealArray multiply(int m,int n,int k,const RealArray& left,const RealArray& right,bool trans_right)
    {
        constexpr bool trans_left = false;
        return multiply(m, n, k, left, right, trans_right, trans_left);
    }
    RealArray multiply(int m,int n,int k,const RealArray& left,const RealArray& right,bool trans_right,bool trans_left)
    {
        if (left.size()!=size_t(m)*k || right.size()!=size_t(n)*k)
            throw std::invalid_argument("RI-RS GEMM shape");
        const size_t out_elems = size_t(m) * n;
        if (!out_elems || !k) return RealArray(out_elems);
        lhs_buf.load(left);
        rhs_buf.load(right);
        RealArray out(out_elems);
        prod_buf.reserve(out_elems);
        const double one = 1.;
        const double zero = 0.;
        const cublasOperation_t op_left = trans_left ? CUBLAS_OP_T : CUBLAS_OP_N;
        const cublasOperation_t op_right = trans_right ? CUBLAS_OP_T : CUBLAS_OP_N;
        const int lda = trans_left ? k : m;
        const int ldb = trans_right ? n : k;
        const cublasStatus_t status = cublasDgemm(handle, op_left, op_right, m, n, k, &one,
                                                  lhs_buf.ptr, lda, rhs_buf.ptr, ldb, &zero, prod_buf.ptr, m);
        if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("RI-RS GEMM failed");
        double* prod_ptr = out.data();
        const size_t bytes = out_elems * sizeof(double);
        const cudaError_t copied = cudaMemcpy(prod_ptr, prod_buf.ptr, bytes, cudaMemcpyDeviceToHost);
        if (copied != cudaSuccess) throw std::runtime_error("RI-RS GEMM download failed");
        return out;
    }
};

template<class T>
struct DeviceRecords
{
    Buffer storage;
    T* ptr = nullptr;
    void load(const std::vector<T>& records) { ptr = upload_records(storage,records); }
    void clear()
    {
        storage.clear();
        ptr = nullptr;
    }
};

struct Cuda
{
    using Buffer = rirs::Buffer;
    using Index = CudaBuffer<int>;
    template<class T> using Records = DeviceRecords<T>;
    using Matrices = GpuGemm;
    using Blas = BlasHandle;
    static constexpr bool streaming = true;
    static int padded(int k)
    {
        constexpr int alignment = 64;
        return alignment*((k+alignment-1)/alignment);
    }
    static void factor_gram(RealArray& gram, RealArray& fit_rhs, int n, int nrhs);
    static void solve_gram(const RealArray& factor, RealArray& rhs, int n, int nrhs);
};

namespace distributed
{
/// Propagate CUDA status at the failing operation.
inline void check(int code, const char* operation)
{
    if (code) throw std::runtime_error(operation);
}

/// Copy a contiguous panel to the active GPU.
template<class T>
inline void upload(T* device, const T* host, size_t elements)
{
    if (!elements) return;
    const size_t bytes = checked_product(elements, sizeof(T));
    const cudaError_t status = cudaMemcpy(device, host, bytes, cudaMemcpyHostToDevice);
    check(status, "upload");
}

/// Retrieve a contiguous panel from the active GPU.
template<class T>
inline void download(T* host, const T* device, size_t elements)
{
    if (!elements) return;
    const size_t bytes = checked_product(elements, sizeof(T));
    const cudaError_t status = cudaMemcpy(host, device, bytes, cudaMemcpyDeviceToHost);
    check(status, "download");
}
}
}
#endif
