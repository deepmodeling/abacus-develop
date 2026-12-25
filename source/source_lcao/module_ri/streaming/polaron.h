#ifndef ABACUS_RIRS_POLARON_H
#define ABACUS_RIRS_POLARON_H
#include "matrix_collective.h"
#include "adaptive.h"
#include <RI/global/Tensor.h>
#include "source_base/module_mixing/broyden_mixing.h"

namespace rirs
{
template<class Info>
void check_operator_mixing(const Info& info)
{
    if (std::getenv("RIRS_MIX_OPERATOR") && (!info.separate_loop || info.mixing_beta_for_loop1 != 1.))
        throw std::invalid_argument("operator mixing requires unmixed separate-loop densities");
}

// Mix full spin operators together. The quadrature and adjoint always see
// occupied, positive semidefinite densities from the preceding diagonalization.
struct ExchangeHistory
{
    Base_Mixing::Broyden_Mixing mix{8};
    Base_Mixing::Mixing_Data data;
    Row input;

    explicit ExchangeHistory(const Row& initial):input(initial)
    {
        mix.mixing_beta=1.;
        const size_t bytes=checked_product(input.size(),sizeof(double));
        checked_product(bytes,mix.data_ndim);
        data.resize(mix.data_ndim,input.size(),sizeof(double));
        if (!data.data && bytes) throw std::bad_alloc();
    }

    void advance(Row& output)
    {
        Base_Mixing::Mixing& base=mix;
        base.push_data(data,input.data(),output.data(),nullptr,true);
        base.cal_coef(data,[this](double* a,double* b) {
            return std::inner_product(a,a+input.size(),b,0.);
        });
        base.mix_data(data,output.data());
        input=output;
    }
};

template<class Ex>
void mix_exchange(Kernel& k,Ex& ex,int rank)
{
    if(k.confirmation.consume())
    {
        k.exchange_history.reset();
        if(!rank) std::printf("EXCHANGE_OPERATOR physical\n");
        return;
    }
    const int m=k.ao.back();
    const size_t entries=checked_product(size_t(m)*m,ex.Hexxs.size());
    Row op(entries);
    const std::function<void(bool)> transfer=[&](bool pack) {
        size_t at=0;
        using Spin=typename decltype(ex.Hexxs)::value_type;
        for(Spin& spin:ex.Hexxs)
            for(typename Spin::value_type& row:spin)
                for(typename Spin::mapped_type::value_type& col:row.second)
                {
                    RI::Tensor<double>& block=col.second;
                    for(size_t i=0;i<block.shape[0];++i)
                        for(size_t j=0;j<block.shape[1];++j,++at)
                            if(pack) op[at]=block(i,j);
                            else block(i,j)=op[at];
                }
        if(at!=op.size()) throw std::runtime_error("incomplete Gamma exchange");
    };
    int extrapolated=0;
    if(!rank)
    {
        transfer(true);
        if(!k.exchange_history)
            k.exchange_history=std::make_shared<ExchangeHistory>(op);
        else
        {
            k.exchange_history->advance(op);
            extrapolated=1;
        }
        std::printf("EXCHANGE_OPERATOR %s\n",extrapolated?"mixed":"physical");
    }
    Parallel_Common::bcast_data(&extrapolated,1,k.comm,0);
    k.confirmation.extrapolated=extrapolated;
    if(extrapolated)
    {
        broadcast_matrix(op.data(),op.size(),k.comm);
        transfer(false);
    }
}

template<class D, class Ex>
void update(Kernel& k, const D& ds, Ex& ex)
{
    if (ds.size()!=1 && ds.size()!=2)
        throw std::invalid_argument("RI-RS requires one or two spin densities");
    const double start=barrier(k.comm);
    release_ks_solver();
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
                        d[k.ao[a]+i+size_t(m)*(k.ao[b]+j)]+=right.second(i,j);
            }
        sum_matrix(d.data(),d.size(),k.comm);
        Row h;
        const double value = k.linear ? k.linear->exchange_spin(s, k.points, d, h, k.keep_density, k.comm)
                                      : adaptive(k, gpu, d, &h, nullptr);
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite RI-RS exchange energy");
        ex.Eexx-=(ds.size()==1?2.:1.)*value;
        if (k.linear)
        {
            for (const typename D::value_type::value_type& left : ds[s])
            {
                const int a = left.first;
                const size_t na = k.ao[a + 1] - k.ao[a];
                for (const typename D::value_type::mapped_type::value_type& right : left.second)
                {
                    const int b = right.first.first;
                    const size_t nb = k.ao[b + 1] - k.ao[b];
                    RI::Tensor<double> block({na, nb});
                    for (size_t i = 0; i < na; ++i)
                        for (size_t j = 0; j < nb; ++j)
                        {
                            const double element = -h[k.ao[a] + i + size_t(m) * (k.ao[b] + j)]
                                                   - h[k.ao[b] + j + size_t(m) * (k.ao[a] + i)];
                            if (!std::isfinite(element))
                                throw std::runtime_error("nonfinite RI-RS exchange matrix");
                            block(i, j) = element;
                        }
                    ex.Hexxs[s][a][{b, {0, 0, 0}}] = std::move(block);
                }
            }
        }
        else
        {
            for (int a=0;a+1<int(k.ao.size());++a)
                for (int b=0;b+1<int(k.ao.size());++b)
                {
                    const size_t na=k.ao[a+1]-k.ao[a];
                    const size_t nb=k.ao[b+1]-k.ao[b];
                    RI::Tensor<double> block({na,nb});
                    for (size_t i=0;i<na;++i)
                        for (size_t j=0;j<nb;++j)
                        {
                            const double element=-h[k.ao[a]+i+size_t(m)*(k.ao[b]+j)]-h[k.ao[b]+j+size_t(m)*(k.ao[a]+i)];
                            if (!std::isfinite(element)) throw std::runtime_error("nonfinite RI-RS exchange matrix");
                            block(i,j)=element;
                        }
                    ex.Hexxs[s][a][{b,{0,0,0}}]=std::move(block);
                }
        }
        if (k.keep_density || !k.linear) k.densities.push_back(std::move(d));
    }
    if (std::getenv("RIRS_MIX_OPERATOR")) mix_exchange(k,ex,k.rank);
    const double elapsed=barrier(k.comm)-start;
    std::printf("RIRS_IO,exchange,%d,%.9g,%lld\n",k.rank,elapsed,writes()-before);
}
template<class D>
void update_gamma(Kernel& k,const D& ds,Exx_LRI<double>& ex)
{
    update(k,ds,ex);
}
template<class D>
void update_gamma(Kernel&,const D&,Exx_LRI<std::complex<double>>&)
{
    throw std::logic_error("complex density on the real Gamma path");
}
} // namespace rirs
#endif
