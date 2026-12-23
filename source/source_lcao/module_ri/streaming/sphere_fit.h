#ifndef ABACUS_RIRS_SPHERE_FIT_H
#define ABACUS_RIRS_SPHERE_FIT_H
#include "gpu.h"
#include <cusolverDn.h>

namespace rirs
{
class SphereFit
{
    cusolverDnHandle_t handle;
    Buffer a;
    Buffer b;
    Buffer work;
    Buffer info;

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

    // All columns in the density-dependent fit use the same full index set.
    // Scale the RHS in place to avoid a second n by p copy on the owning rank.
    Row solve_full(const Row& gram,Row y,int n,int p,double lambda)
    {
        Row scale(n);
        for(int i=0;i<n;++i) scale[i]=1/std::max(1e-15,gram[size_t(i)*(n+1)]);
        {
            Row mat(size_t(n)*n);
            #pragma omp parallel for
            for(int j=0;j<n;++j)
            {
                const size_t column=size_t(n)*j;
                for(int i=0;i<=j;++i)
                {
                    const double g=gram[i+column];
                    mat[i+column]=g*g*scale[i]*scale[j];
                }
                mat[j+column]+=lambda;
            }
            a.load(mat);
        }
        rescale(y,scale,n,p);
        solve_device(y,n,p);
        rescale(y,scale,n,p);
        return y;
    }

    Row solve_transfer(Row mat,Row rhs,const Row& scale,int n,int p,double lambda)
    {
        for(int j=0;j<n;++j)
        {
            for(int i=0;i<=j;++i) mat[i+size_t(j)*n]*=scale[i]*scale[j];
            mat[j+size_t(j)*n]+=lambda;
        }
        a.load(mat);
        rescale(rhs,scale,n,p);
        solve_device(rhs,n,p);
        rescale(rhs,scale,n,p);
        return rhs;
    }

  private:
    static void rescale(Row& y,const Row& scale,int r,int p)
    {
        #pragma omp parallel for
        for(int q=0;q<p;++q)
            for(int i=0;i<r;++i) y[i+size_t(r)*q]*=scale[i];
    }

    void solve_device(Row& y,int r,int p)
    {
        b.load(y);
        int lwork=0;
        if (cusolverDnDpotrf_bufferSize(handle,CUBLAS_FILL_MODE_UPPER,r,a.data,r,&lwork)
            !=CUSOLVER_STATUS_SUCCESS) throw std::runtime_error("cuSOLVER workspace");
        work.reserve(lwork);
        int* devinfo=reinterpret_cast<int*>(info.data);
        check(cusolverDnDpotrf(handle,CUBLAS_FILL_MODE_UPPER,r,a.data,r,work.data,lwork,devinfo));
        check(cusolverDnDpotrs(handle,CUBLAS_FILL_MODE_UPPER,r,p,a.data,r,b.data,r,devinfo));
        if (cudaMemcpy(y.data(),b.data,y.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("fit download failed");
    }
};
} // namespace rirs
#endif
