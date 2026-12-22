#pragma once
#include "gpu.h"

namespace rirs
{
// Gradient of sum_liq Y_li (Y C)_liq (VZ)_ql with respect to Y = X D.
// Folded C includes the factor two from the two RI centers.
inline void cross_gradient(GPU& gpu,Row& gradient,const Row& y,const Row& folded,
                           const Row& vz,int n,int m,int first,int w,int p)
{
    Row cy=gpu.multiply(n,w*p,m,y,folded);
    #pragma omp parallel for
    for(int i=0;i<w;++i)
        for(int q=0;q<p;++q)
            for(int l=0;l<n;++l)
            {
                const int j=l+n*(first+i),k=l+n*(i+w*q);
                gradient[j]+=cy[k]*vz[q+p*l];
                cy[k]=y[j]*vz[q+p*l];
            }
    auto other=gpu.multiply(n,m,w*p,cy,folded,true);
    for(size_t i=0;i<other.size();++i) gradient[i]+=other[i];
}

// X has n grid rows and m AO columns. Local stores a transposed row slice.
inline Row exchange(GPU& gpu, const Row& x, const Row& local, const Row& k,
                    const Row& d, int m, int n, int width)
{
    Row y=gpu.multiply(m,width,m,d,local);
    Row rho=gpu.multiply(n,width,m,x,y);
    if (k.size()!=rho.size()) throw std::invalid_argument("kernel partition");
    for (size_t i=0;i<rho.size();++i) rho[i]*=k[i];
    Row xt(size_t(m)*n);
    for (int j=0;j<m;++j)
        for (int i=0;i<n;++i) xt[j+i*m]=x[i+j*n];
    Row partial=gpu.multiply(m,width,n,xt,rho);
    return gpu.multiply(m,m,width,partial,local,true);
}
} // namespace rirs
