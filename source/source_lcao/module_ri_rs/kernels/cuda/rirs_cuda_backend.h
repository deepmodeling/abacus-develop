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
struct DeviceBuffer
{
    T* data = nullptr;
    size_t capacity = 0;
    DeviceBuffer() = default;
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;
    ~DeviceBuffer() { clear(); }

    void clear()
    {
        if (data) base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(data);
        data = nullptr;
        capacity = 0;
    }

    void reserve(size_t count)
    {
        if (count <= capacity) return;
        checked_product(count, sizeof(T));
        base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(data, count);
        capacity = count;
    }

    void load(const std::vector<T>& host)
    {
        if (host.empty()) return;
        const size_t count = host.size();
        reserve(count);
        const T* source = host.data();
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            data, source, count);
    }

    void zero(size_t count)
    {
        if (!count) return;
        reserve(count);
        base_device::memory::set_memory_op<T, base_device::DEVICE_GPU>()(data, 0, count);
    }
};
using Buffer = DeviceBuffer<double>;

/// The ABACUS device allocator is instantiated for arithmetic types.
template<class T>
T* upload_records(Buffer& buffer, const std::vector<T>& records)
{
    static_assert(sizeof(T)%sizeof(double) == 0, "Unaligned CUDA record");
    const size_t bytes = sizeof(T)*records.size();
    buffer.reserve(bytes/sizeof(double));
    if (bytes && cudaMemcpy(buffer.data,records.data(),bytes,cudaMemcpyHostToDevice) != cudaSuccess)
        throw std::runtime_error("RI-RS record upload failed");
    return reinterpret_cast<T*>(buffer.data);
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
class GPU : private BlasHandle
{
    Buffer a;
    Buffer b;
    Buffer c;

  public:
    void clear()
    {
        a.clear();
        b.clear();
        c.clear();
    }

    Row multiply(int m, int n, int k, const Row& left, const Row& right)
    {
        return multiply(m, n, k, left, right, false, false);
    }
    Row multiply(int m,int n,int k,const Row& left,const Row& right,bool transpose)
    {
        return multiply(m,n,k,left,right,transpose,false);
    }
    Row multiply(int m,int n,int k,const Row& left,const Row& right,bool transpose,bool transpose_left)
    {
        if (left.size()!=size_t(m)*k || right.size()!=size_t(n)*k)
            throw std::invalid_argument("RI-RS GEMM shape");
        if (!m || !n || !k) return Row(size_t(m)*n);
        a.load(left);
        b.load(right);
        Row out(size_t(m)*n);
        c.reserve(out.size());
        const double one = 1.;
        const double zero = 0.;
        const cublasOperation_t op_left = transpose_left ? CUBLAS_OP_T : CUBLAS_OP_N;
        const cublasOperation_t op_right = transpose ? CUBLAS_OP_T : CUBLAS_OP_N;
        const int lda = transpose_left ? k : m;
        const int ldb = transpose ? n : k;
        if (cublasDgemm(handle,op_left,op_right,
                        m,n,k,&one,a.data,lda,b.data,ldb,&zero,c.data,m)!=CUBLAS_STATUS_SUCCESS
            || cudaMemcpy(out.data(),c.data,out.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("RI-RS GEMM failed");
        return out;
    }
};

template<class T>
struct DeviceRecords
{
    Buffer storage;
    T* data = nullptr;
    void load(const std::vector<T>& records) { data = upload_records(storage,records); }
    void clear()
    {
        storage.clear();
        data = nullptr;
    }
};

struct Cuda
{
    using Buffer = rirs::Buffer;
    using Index = DeviceBuffer<int>;
    template<class T> using Records = DeviceRecords<T>;
    using Matrices = GPU;
    using Blas = BlasHandle;
    static constexpr bool streaming = true;
    static int padded(int k)
    {
        constexpr int alignment = 64;
        return alignment*((k+alignment-1)/alignment);
    }
    static void factorize(Row& gram, Row& moment, int n, int p);
    static void solve(const Row& factor, Row& rhs, int n, int p);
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
    check(cudaMemcpy(device, host, bytes, cudaMemcpyHostToDevice), "upload");
}

/// Retrieve a contiguous panel from the active GPU.
template<class T>
inline void download(T* host, const T* device, size_t elements)
{
    if (!elements) return;
    const size_t bytes = checked_product(elements, sizeof(T));
    check(cudaMemcpy(host, device, bytes, cudaMemcpyDeviceToHost), "download");
}
}
}
#endif
