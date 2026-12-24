#ifndef ABACUS_RIRS_SPHERE_FIT_H
#define ABACUS_RIRS_SPHERE_FIT_H
#include "local_solver.h"

namespace rirs
{
class SphereFit
{
    LocalSolver solver;
    Buffer a;
    Buffer b;

  public:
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
        solver.factor(CUBLAS_FILL_MODE_UPPER,r,a.data,"Bloch Gram factorization");
        solver.solve(CUBLAS_FILL_MODE_UPPER,r,p,a.data,b.data);
        if (cudaMemcpy(y.data(),b.data,y.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("fit download failed");
    }
};
} // namespace rirs
#endif
