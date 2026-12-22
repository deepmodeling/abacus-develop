#pragma once
#include "gpu.h"
#include "support.h"
#include <cusolverDn.h>

namespace rirs
{
class SphereFit
{
    cusolverDnHandle_t handle;
    Buffer a,b,work,info;

    void check(cusolverStatus_t status)
    {
        int code=-1;
        if (status!=CUSOLVER_STATUS_SUCCESS ||
            cudaMemcpy(&code,info.data,sizeof(code),cudaMemcpyDeviceToHost)!=cudaSuccess || code)
            throw std::runtime_error("RI-RS GPU Cholesky failed");
    }
  public:
    SphereFit()
    {
        if (cusolverDnCreate(&handle)!=CUSOLVER_STATUS_SUCCESS)
            throw std::runtime_error("cuSOLVER init");
        info.reserve(1);
    }
    ~SphereFit() { cusolverDnDestroy(handle); }

    // gram contains the AO overlap of sampled rows, before squaring.
    Row solve(const Row& gram, const Row& rhs, const std::vector<int>& index, int n, int p)
    {
        const int r=index.size();
        Row mat(size_t(r)*r),scale(r),y(size_t(r)*p);
        for (int i=0;i<r;++i)
            scale[i]=1/std::max(1e-15,gram[index[i]*(n+1)]);
        #pragma omp parallel for
        for (int j=0;j<r;++j)
        {
            for (int i=0;i<=j;++i)
            {
                double g=gram[index[i]+n*index[j]];
                mat[i+r*j]=g*g*scale[i]*scale[j];
            }
            mat[j*(1+r)]+=1e-8;
        }
        for (int q=0;q<p;++q)
            for (int i=0;i<r;++i) y[i+r*q]=scale[i]*rhs[index[i]+n*q];
        a.load(mat);
        b.load(y);
        int lwork=0;
        if (cusolverDnDpotrf_bufferSize(handle,CUBLAS_FILL_MODE_UPPER,r,a.data,r,&lwork)
            !=CUSOLVER_STATUS_SUCCESS) throw std::runtime_error("cuSOLVER workspace");
        work.reserve(lwork);
        auto devinfo=reinterpret_cast<int*>(info.data);
        check(cusolverDnDpotrf(handle,CUBLAS_FILL_MODE_UPPER,r,a.data,r,work.data,lwork,devinfo));
        check(cusolverDnDpotrs(handle,CUBLAS_FILL_MODE_UPPER,r,p,a.data,r,b.data,r,devinfo));
        if (cudaMemcpy(y.data(),b.data,y.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("fit download failed");
        Row result(size_t(n)*p);
        for (int q=0;q<p;++q)
            for (int i=0;i<r;++i) result[index[i]+n*q]=scale[i]*y[i+r*q];
        return result;
    }
};
} // namespace rirs
