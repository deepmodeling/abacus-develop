#ifndef ABACUS_RIRS_RAW_KERNEL_H
#define ABACUS_RIRS_RAW_KERNEL_H
#include "sphere_fit.h"
#include "becke_response.h"
namespace rirs
{
inline Row metric_eigenvectors(Row a,int p,Row& spectrum)
{
    cusolverDnHandle_t h;
    cusolverDnCreate(&h);
    Buffer d;
    Buffer w;
    Buffer work;
    Buffer info;
    d.load(a);
    w.reserve(p);
    info.reserve(1);
    int len=0;
    int status=-1;
    cusolverDnDsyevd_bufferSize(h,CUSOLVER_EIG_MODE_VECTOR,CUBLAS_FILL_MODE_UPPER,p,d.data,p,w.data,&len);
    work.reserve(len);
    cusolverDnDsyevd(h,CUSOLVER_EIG_MODE_VECTOR,CUBLAS_FILL_MODE_UPPER,p,d.data,p,w.data,
                      work.data,len,reinterpret_cast<int*>(info.data));
    cudaMemcpy(&status,info.data,sizeof(status),cudaMemcpyDeviceToHost);
    if(status) throw std::runtime_error("metric diagonalization failed");
    Row ev(p);
    cudaMemcpy(ev.data(),w.data,p*sizeof(double),cudaMemcpyDeviceToHost);
    cudaMemcpy(a.data(),d.data,a.size()*sizeof(double),cudaMemcpyDeviceToHost);
    cusolverDnDestroy(h);
    spectrum=std::move(ev);
    return a;
}

// Periodic partition with a compact pair switch. Beyond 2.5 bohr
// from the nearest distance a center loses its comparison to the nearest.
template<int iterations>
inline double partition(Point q,const Points& centers)
{
    const double own=(q-centers[0]).norm();
    double nearest=own;
    Row dist;
    for(const Point& c:centers)
    {
        dist.push_back((q-c).norm());
        nearest=std::min(nearest,dist.back());
        if(own>=nearest+partition_width) return 0;
    }
    return partition_response<iterations>(dist,nullptr);
}

}
#endif
