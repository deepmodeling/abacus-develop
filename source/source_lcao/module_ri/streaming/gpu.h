#pragma once
#include "sample.h"
#include <cuda_runtime.h>
#include <cublas_v2.h>

namespace rirs
{
struct Buffer
{
    double* data=nullptr;
    size_t capacity=0;
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { cudaFree(data); }
    void reserve(size_t n)
    {
        if (capacity>=n) return;
        cudaFree(data);
        data=nullptr;
        capacity=0;
        if (cudaMalloc(&data,n*sizeof(double))!=cudaSuccess) throw std::bad_alloc();
        capacity=n;
    }
    void load(const Row& x)
    {
        reserve(x.size());
        if (cudaMemcpy(data,x.data(),x.size()*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess)
            throw std::runtime_error("RI-RS GPU upload failed");
    }
};

class GPU
{
    cublasHandle_t handle;
    Buffer a,b,c;

  public:
    GPU()
    {
        if (cublasCreate(&handle)!=CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    }
    ~GPU() { cublasDestroy(handle); }
    Row multiply(int m,int n,int k,const Row& left,const Row& right,bool transpose=false)
    {
        if (left.size()!=size_t(m)*k || right.size()!=size_t(n)*k)
            throw std::invalid_argument("RI-RS GEMM shape");
        a.load(left);
        b.load(right);
        Row out(size_t(m)*n);
        c.reserve(out.size());
        const double one=1,zero=0;
        if (cublasDgemm(handle,CUBLAS_OP_N,transpose?CUBLAS_OP_T:CUBLAS_OP_N,
                        m,n,k,&one,a.data,m,b.data,transpose?n:k,&zero,c.data,m)!=CUBLAS_STATUS_SUCCESS
            || cudaMemcpy(out.data(),c.data,out.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("RI-RS GEMM failed");
        return out;
    }
};
} // namespace rirs
