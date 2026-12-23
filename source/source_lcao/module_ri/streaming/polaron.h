#ifndef ABACUS_RIRS_POLARON_H
#define ABACUS_RIRS_POLARON_H
#include "benchmark.h"
#include "adaptive.h"

namespace rirs
{
template<class D, class Ex>
void update(Kernel& k, const D& ds, Ex& ex)
{
    const double start=barrier(k.comm);
    const auto io=writes();
    int rank;
    MPI_Comm_rank(k.comm,&rank);
    const int m=k.ao.back(),n=k.x.size()/m,w=k.local.size()/m;
    GPU gpu;
    ex.Hexxs.clear();
    ex.Hexxs.resize(ds.size());
    ex.Eexx=0;
    k.densities.clear();
    k.differentiated=false;
    for (size_t s=0;s<ds.size();++s)
    {
        Row d(m*m);
        for (const auto& left:ds[s])
            for (const auto& right:left.second)
            {
                int a=left.first,b=right.first.first;
                for (int i=0;i<k.ao[a+1]-k.ao[a];++i)
                    for (int j=0;j<k.ao[b+1]-k.ao[b];++j)
                        d[k.ao[a]+i+m*(k.ao[b]+j)]+=right.second(i,j);
            }
        MPI_Allreduce(MPI_IN_PLACE,d.data(),d.size(),MPI_DOUBLE,MPI_SUM,k.comm);
        Row h;
        double value=0;
        if(k.integrate) value=adaptive(k,gpu,d,&h);
        else h=exchange(gpu,k.x,k.local,k.kernel,d,m,n,w);
        if(k.dunlap)
        {
            auto y=gpu.multiply(n,m,m,k.x,d);
            Row grad(y.size()),xt(y.size());
            for(size_t a=0;a<k.tiles.size();++a)
            {
                const auto& t=k.tiles[a];
                if(!t.folded.empty())
                    cross_gradient(gpu,grad,y,t.folded,t.vz,n,m,k.ao[a],k.ao[a+1]-k.ao[a],t.vz.size()/n);
            }
            for(int j=0;j<m;++j)
                for(int i=0;i<n;++i) xt[j+i*m]=k.x[i+j*n];
            auto cross=gpu.multiply(m,m,n,xt,grad);
            for(size_t i=0;i<h.size();++i) h[i]=cross[i]-h[i];
        }
        if(!k.integrate) Parallel_Common::reduce_data(h.data(),h.size(),k.comm);
        double trace=std::inner_product(h.begin(),h.end(),d.begin(),0.);
        if(k.integrate && !rank) std::printf("EULER %.15g\n",trace-value);
        ex.Eexx-=(ds.size()==1?2.:1.)*(k.integrate?value:trace);
        for (int a=0;a+1<int(k.ao.size());++a)
            for (int b=0;b+1<int(k.ao.size());++b)
            {
                size_t na=k.ao[a+1]-k.ao[a],nb=k.ao[b+1]-k.ao[b];
                RI::Tensor<double> block({na,nb});
                for (size_t i=0;i<na;++i)
                    for (size_t j=0;j<nb;++j)
                        block(i,j)=-h[k.ao[a]+i+m*(k.ao[b]+j)]-h[k.ao[b]+j+m*(k.ao[a]+i)];
                ex.Hexxs[s][a][{b,{0,0,0}}]=std::move(block);
            }
        k.densities.push_back(std::move(d));
    }
    double elapsed=barrier(k.comm)-start;
    long long bytes=writes()-io;
    if(k.integrate) std::printf("RIRS_IO,exchange,%d,%.9g,%lld\n",rank,elapsed,bytes);
    MPI_Allreduce(MPI_IN_PLACE,&bytes,1,MPI_LONG_LONG,MPI_SUM,k.comm);
    if (!rank) std::printf("POLARON spins=%zu seconds=%.6f raw_Ry=%.15g bytes=%lld\n",ds.size(),elapsed,ex.Eexx,bytes);
}
} // namespace rirs
#endif
