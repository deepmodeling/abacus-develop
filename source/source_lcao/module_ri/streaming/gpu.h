#ifndef ABACUS_RIRS_GPU_H
#define ABACUS_RIRS_GPU_H
#include "sample.h"
#include "bloch.h"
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
    void clear()
    {
        cudaFree(data);
        data=nullptr;
        capacity=0;
    }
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
        if (x.empty()) return;
        reserve(x.size());
        if (cudaMemcpy(data,x.data(),x.size()*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess)
            throw std::runtime_error("RI-RS GPU upload failed");
    }
};

class GPU
{
    cublasHandle_t handle;
    Buffer a;
    Buffer b;
    Buffer c;

  public:
    GPU()
    {
        if (cublasCreate(&handle)!=CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    }
    ~GPU() { cublasDestroy(handle); }
    void clear() { a.clear(); b.clear(); c.clear(); }
    // The N-point transform is shared by all entries of a block.
    // Batched products stay diagonal in the transfer index.
    Matrix product(int rows,int cols,int inner,int count,const Matrix& x,const Matrix& y,
                   bool left_adjoint,bool right_adjoint,double scale)
    {
        const size_t l=size_t(rows)*inner;
        const size_t r=size_t(inner)*cols;
        const size_t o=size_t(rows)*cols;
        if (x.size()!=l*count || y.size()!=r*count) throw std::invalid_argument("Bloch GEMM shape");
        a.reserve(2*x.size());
        b.reserve(2*y.size());
        Matrix z(o*count);
        c.reserve(2*z.size());
        const size_t xbytes=sizeof(Complex)*x.size();
        const size_t ybytes=sizeof(Complex)*y.size();
        const size_t zbytes=sizeof(Complex)*z.size();
        const cublasOperation_t tx=left_adjoint?CUBLAS_OP_C:CUBLAS_OP_N;
        const cublasOperation_t ty=right_adjoint?CUBLAS_OP_C:CUBLAS_OP_N;
        const int lda=left_adjoint?inner:rows;
        const int ldb=right_adjoint?cols:inner;
        const cuDoubleComplex alpha={scale,0};
        const cuDoubleComplex beta={0,0};
        cuDoubleComplex* da=reinterpret_cast<cuDoubleComplex*>(a.data);
        cuDoubleComplex* db=reinterpret_cast<cuDoubleComplex*>(b.data);
        cuDoubleComplex* dc=reinterpret_cast<cuDoubleComplex*>(c.data);
        if (cudaMemcpy(da,x.data(),xbytes,cudaMemcpyHostToDevice)!=cudaSuccess ||
            cudaMemcpy(db,y.data(),ybytes,cudaMemcpyHostToDevice)!=cudaSuccess ||
            cublasZgemmStridedBatched(handle,tx,ty,rows,cols,inner,&alpha,da,lda,l,db,ldb,r,
                                      &beta,dc,rows,o,count)!=CUBLAS_STATUS_SUCCESS ||
            cudaMemcpy(z.data(),dc,zbytes,cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("Bloch matrix product failed");
        return z;
    }

    Matrix transform(const Mesh& mesh,const Matrix& x,bool inverse)
    {
        const int elements=x.size()/mesh.count;
        const double normalization=inverse?1./mesh.count:1.;
        return product(elements,mesh.count,mesh.count,1,x,mesh.phases,false,inverse,normalization);
    }

    // Accumulate the reciprocal-space blocks without transferring p*p per block.
    void accumulate_outer(int p,int k,const Row& block,bool first)
    {
        a.load(block);
        c.reserve(size_t(p)*p);
        const double one=1;
        const double beta=first?0.:1.;
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,p,p,k,&one,a.data,p,a.data,p,
                       &beta,c.data,p)!=CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("reciprocal metric accumulation");
    }
    void download(Row& out)
    {
        if(c.capacity<out.size() ||
           cudaMemcpy(out.data(),c.data,out.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("RI-RS GPU download failed");
    }
    void load_left(const Row& left) { a.load(left); }
    Row apply_left(int p,int k,const Row& block)
    {
        b.load(block);
        c.reserve(block.size());
        const double one=1;
        const double zero=0;
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,p,k,p,&one,a.data,p,b.data,p,
                       &zero,c.data,p)!=CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("reciprocal metric adjoint");
        Row result(block.size());
        download(result);
        return result;
    }
    Row multiply(int m,int n,int k,const Row& left,const Row& right,bool transpose=false)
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
        const double one=1,zero=0;
        if (cublasDgemm(handle,transpose_left?CUBLAS_OP_T:CUBLAS_OP_N,transpose?CUBLAS_OP_T:CUBLAS_OP_N,
                        m,n,k,&one,a.data,transpose_left?k:m,b.data,transpose?n:k,&zero,c.data,m)!=CUBLAS_STATUS_SUCCESS
            || cudaMemcpy(out.data(),c.data,out.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("RI-RS GEMM failed");
        return out;
    }
};
} // namespace rirs
#endif
