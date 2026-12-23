#ifndef ABACUS_RIRS_SPHERE_FIT_H
#define ABACUS_RIRS_SPHERE_FIT_H
#include "gpu.h"
#include "support.h"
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
    Row solve_full(const Row& gram,Row y,int n,int p,double lambda,
                   const std::vector<int>* index=nullptr)
    {
        const int r=index?index->size():n;
        Row scale(r);
        for(int i=0;i<r;++i) scale[i]=1/std::max(1e-15,gram[size_t(index?(*index)[i]:i)*(n+1)]);
        {
            Row mat(size_t(r)*r);
            #pragma omp parallel for
            for(int j=0;j<r;++j)
            {
                const size_t column=size_t(r)*j;
                const size_t jg=index?(*index)[j]:j;
                for(int i=0;i<=j;++i)
                {
                    const size_t ig=index?(*index)[i]:i;
                    const double g=gram[ig+n*jg];
                    mat[i+column]=g*g*scale[i]*scale[j];
                }
                mat[j+column]+=lambda;
            }
            a.load(mat);
        }
        rescale(y,scale,r,p);
        solve_device(y,r,p);
        rescale(y,scale,r,p);
        return y;
    }

    // gram contains the AO overlap of sampled rows, before squaring.
    Row solve(const Row& gram, const Row& rhs, const std::vector<int>& index, int n, int p,
              double lambda=1e-8)
    {
        const int r=index.size();
        Row y(size_t(r)*p);
        for (int q=0;q<p;++q)
            for (int i=0;i<r;++i) y[i+r*q]=rhs[index[i]+n*q];
        y=solve_full(gram,std::move(y),n,p,lambda,&index);
        Row result(size_t(n)*p);
        for (int q=0;q<p;++q)
            for (int i=0;i<r;++i) result[index[i]+n*q]=y[i+r*q];
        return result;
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
