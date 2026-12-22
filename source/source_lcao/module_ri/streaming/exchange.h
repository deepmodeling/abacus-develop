#pragma once
#include "gpu.h"

namespace rirs
{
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
