#ifndef ABACUS_RIRS_ADAPTIVE_H
#define ABACUS_RIRS_ADAPTIVE_H
#include "benchmark.h"
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
#include "distributed_fit.h"
#endif
namespace rirs {
// Return F=tr(Z^T G Z V^-1) and half its derivative before spin and sign.
struct IonicBars
{
    Row x;
    Row v;
    Row xd;
    Buffer metric;
};
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
inline double adaptive_blocks(Kernel& k, GPU& gpu, const Row& d, Row* gradient, IonicBars* bars)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    const int local = k.rows.size();
    const int m = k.ao.back();
    const int n = k.points.size();
    const int p = k.metric_width;
    Row xd = gpu.multiply(local, m, m, k.x, d);
    gpu.clear();
    Row y(size_t(local) * p);
    k.integrate(xd, y, false, nullptr);
    Row u;
    double energy;
    {
        distributed::Grid grid(rank, size);
        Row* output = gradient || bars ? &u : nullptr;
        Buffer* dv = bars ? &bars->metric : nullptr;
        energy = distributed::fit(grid, n, m, p, k.kernel, k.x, xd, y, output, dv);
    }
    if (!gradient && !bars) return energy;
    Row back(k.x.size());
    k.integrate(xd, back, true, nullptr);
    if (bars)
    {
        Row copy;
        if (gradient) copy = u;
        Row& dx = gradient ? copy : u;
        for (size_t i = 0; i < dx.size(); ++i) dx[i] = 4 * (dx[i] + back[i]);
        if (!gradient) Row().swap(back);
        bars->x = gpu.multiply(local, m, m, dx, d);
        bars->xd = std::move(xd);
    }
    if (gradient)
    {
        for (size_t i = 0; i < u.size(); ++i) u[i] += 2 * back[i];
        *gradient = gpu.multiply(m, m, local, k.x, u, false, true);
        Parallel_Reduce::reduce_all(gradient->data(), m * m);
    }
    std::printf("BLOCK_FIT,%d,%d,%d,%d,%d,%.16g\n",rank,n,m,p,local,energy);
    return energy;
}
#endif
inline double adaptive(Kernel& k,GPU& gpu,const Row& d,Row* gradient,IonicBars* bars)
{
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    if (!k.rows.empty()) return adaptive_blocks(k,gpu,d,gradient,bars);
#endif
    const int rank=k.rank;
    const int m=k.ao.back();
    const int n=k.x.size()/m;
    const int p=k.metric_width;
    const bool owner=!k.shared_fit || !rank;
    Row xd=gpu.multiply(n,m,m,k.x,d);
    Row a;
    if(owner) a=gpu.multiply(n,n,m,xd,k.x,true);
    if(k.shared_fit) gpu.clear();

    Row rhs(size_t(n)*p);
    k.integrate(xd,rhs,false,nullptr);
    if(k.shared_fit)
        Parallel_Common::reduce_data_to_root(rhs.data(),rhs.size(),k.comm,0);
    else Parallel_Common::reduce_data(rhs.data(),rhs.size(),k.comm);
    Row u;
    double energy=0;
    if(owner)
    {
        constexpr double lambda=1e-8;
        SphereFit solve;
        Row projected=gpu.multiply(n,p,p,rhs,k.kernel);
        Row().swap(rhs);
        Row z=solve.solve_full(a,std::move(projected),n,p,lambda);
        Row w=gpu.multiply(n,n,p,z,z,true);
        long double value=0;
        for(size_t i=0;i<w.size();++i) value+=w[i]*a[i]*a[i];
        energy=value;
        Row squared=a;
        for(double& t:squared) t*=t;
        Row b=solve.solve_full(a,gpu.multiply(n,p,n,squared,z),n,p,lambda);
        if(bars)
        {
            Row zv=gpu.multiply(n,p,p,z,k.kernel,true);
            Row tmp=gpu.multiply(n,p,n,squared,zv);
            bars->v=gpu.multiply(p,p,n,zv,tmp,false,true);
            for(double& t:bars->v) t=-t;
        }
        Row().swap(squared);
        Row bz=gpu.multiply(n,n,p,b,z,true);
        for(int j=0;j<n;++j) for(int i=0;i<n;++i)
        {
            int l=i+j*n;
            w[l]=a[l]*(w[l]-(bz[l]+bz[j+i*n])*(i==j?1+lambda:1));
        }
        Row().swap(bz);
        Row().swap(z);
        Row().swap(a);
        b=gpu.multiply(n,p,p,b,k.kernel,true);
        xd.insert(xd.end(),b.begin(),b.end());
        u=gpu.multiply(n,m,n,w,k.x);
    }
    else Row().swap(rhs);
    if(k.shared_fit)
    {
        gpu.clear();
        Parallel_Common::bcast_data(&energy,1,k.comm);
        xd.resize(size_t(n)*(m+p));
        Parallel_Common::bcast_data(xd.data()+size_t(n)*m,size_t(n)*p,k.comm);
        u.resize(size_t(n)*m);
        Parallel_Common::bcast_data(u.data(),u.size(),k.comm);
    }
    Row back(size_t(n)*m);
    k.integrate(xd,back,true,nullptr);
    Parallel_Common::reduce_data(back.data(),back.size(),k.comm);

    if(bars)
    {
        Row dx=u;
        for(size_t i=0;i<u.size();++i) dx[i]=4*(u[i]+back[i]);
        bars->x=gpu.multiply(n,m,m,dx,d);
        bars->xd=std::move(xd);
        return energy;
    }
    for(size_t i=0;i<u.size();++i) u[i]+=2*back[i];
    *gradient=gpu.multiply(m,m,n,k.x,u,false,true);

    return energy;
}
}
#endif
