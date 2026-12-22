#pragma once
#include "sphere_fit.h"

namespace rirs
{
// Unscaled system A = G .* G + lambda diag(G .* G).
// Return the AO response from -u^T dA z for u=A^-1 bar_z.
inline Row fit_response(GPU& gpu,const Row& x,const Row& gram,const Row& z,
                        const Row& u,int n,int m,int p)
{
    Row a=gpu.multiply(n,n,p,u,z,true);
    #pragma omp parallel for
    for (int j=0;j<n;++j)
        for (int i=0;i<=j;++i)
        {
            const double v=-2*gram[i+j*n]*(a[i+j*n]+a[j+i*n])*(i==j?1+1e-8:1.);
            a[i+j*n]=a[j+i*n]=v;
        }
    return gpu.multiply(n,m,n,a,x);
}
} // namespace rirs
