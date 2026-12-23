#ifndef ABACUS_RIRS_BECKE_RESPONSE_H
#define ABACUS_RIRS_BECKE_RESPONSE_H
#include <algorithm>
#include <cstddef>
#include <vector>

namespace rirs {
// Two compositions retain a C3 cutoff and a less steep angular transition
// than the three-composition Gamma switch, at the same compact support.
template<int iterations>
inline double partition_response(const std::vector<double>& r, std::vector<double>* grad)
{
    const double nearest=*std::min_element(r.begin(),r.end());
    if(grad) grad->assign(r.size(),0.);
    if(r[0]>=nearest+2.5) return 0;
    std::vector<double> weights(r.size());
    double total=0;
    double (*factor)(double,double&)=[](double difference,double& derivative){
        double u=difference/2.5;
        derivative=-.2;
        for(int k=0;k<iterations;++k)
        {
            derivative*=1.5*(1-u*u);
            u*=1.5-.5*u*u;
        }
        return .5*(1-u);
    };
    for(std::size_t i=0;i<r.size();++i) if(r[i]<nearest+2.5)
    {
        double w=1;
        double unused;
        for(std::size_t j=0;j<r.size();++j) if(i!=j && r[j]<r[i]+2.5)
            w*=factor(r[i]-r[j],unused);
        weights[i]=w;
        total+=w;
    }
    const double own=weights[0]/total;
    if(grad) for(std::size_t i=0;i<r.size();++i) if(weights[i])
    {
        double adj=((i==0)-own)*weights[i]/total;
        for(std::size_t j=0;j<r.size();++j) if(i!=j && r[j]<r[i]+2.5)
        {
            double slope;
            double f=factor(r[i]-r[j],slope);
            double change=adj*slope/f;
            (*grad)[i]+=change;
            (*grad)[j]-=change;
        }
    }
    return own;
}

inline double compact_partition(const std::vector<double>& r, std::vector<double>* grad=nullptr)
{
    return partition_response<3>(r,grad);
}
}
#endif
