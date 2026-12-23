#ifndef ABACUS_RIRS_POLARON_H
#define ABACUS_RIRS_POLARON_H
#include "adaptive.h"
#include <RI/global/Tensor.h>

namespace rirs
{
template<class D, class Ex>
void update(Kernel& k, const D& ds, Ex& ex)
{
    if (ds.size()!=1 && ds.size()!=2)
        throw std::invalid_argument("RI-RS requires one or two spin densities");
    const double start=barrier(k.comm);
    const long long before=writes();
    const int m=k.ao.back();
    GPU gpu;
    ex.Hexxs.clear();
    ex.Hexxs.resize(ds.size());
    ex.Eexx=0;
    k.densities.clear();
    k.differentiated=false;
    for (size_t s=0;s<ds.size();++s)
    {
        Row d(size_t(m)*m);
        for (const typename D::value_type::value_type& left:ds[s])
            for (const typename D::value_type::mapped_type::value_type& right:left.second)
            {
                const int a=left.first;
                const int b=right.first.first;
                for (int i=0;i<k.ao[a+1]-k.ao[a];++i)
                    for (int j=0;j<k.ao[b+1]-k.ao[b];++j)
                        d[k.ao[a]+i+m*(k.ao[b]+j)]+=right.second(i,j);
            }
        Parallel_Common::reduce_data(d.data(),d.size(),k.comm);
        Row h;
        const double value=adaptive(k,gpu,d,&h,nullptr);
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite RI-RS exchange energy");
        ex.Eexx-=(ds.size()==1?2.:1.)*value;
        for (int a=0;a+1<int(k.ao.size());++a)
            for (int b=0;b+1<int(k.ao.size());++b)
            {
                const size_t na=k.ao[a+1]-k.ao[a];
                const size_t nb=k.ao[b+1]-k.ao[b];
                RI::Tensor<double> block({na,nb});
                for (size_t i=0;i<na;++i)
                    for (size_t j=0;j<nb;++j)
                    {
                        const double element=-h[k.ao[a]+i+m*(k.ao[b]+j)]-h[k.ao[b]+j+m*(k.ao[a]+i)];
                        if (!std::isfinite(element)) throw std::runtime_error("nonfinite RI-RS exchange matrix");
                        block(i,j)=element;
                    }
                ex.Hexxs[s][a][{b,{0,0,0}}]=std::move(block);
            }
        k.densities.push_back(std::move(d));
    }
    const double elapsed=barrier(k.comm)-start;
    std::printf("RIRS_IO,exchange,%d,%.9g,%lld\n",k.rank,elapsed,writes()-before);
}
} // namespace rirs
#endif
