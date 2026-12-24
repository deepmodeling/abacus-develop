#ifndef ABACUS_RIRS_BECKE_RESPONSE_H
#define ABACUS_RIRS_BECKE_RESPONSE_H
#include "grid_plan.h"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace rirs {
constexpr double partition_width=2.5;
// Two compositions retain a C3 cutoff and a less steep angular transition
// than the three-composition Gamma switch, at the same compact support.
template<int iterations>
inline double partition_response(const std::vector<double>& r, std::vector<double>* grad)
{
    const double nearest=*std::min_element(r.begin(),r.end());
    if(grad) grad->assign(r.size(),0.);
    if(r[0]>=nearest+partition_width) return 0;
    std::vector<double> weights(r.size());
    double total=0;
    double (*factor)(double,double&)=[](double difference,double& derivative){
        double u=difference/partition_width;
        derivative=-.5/partition_width;
        for(int k=0;k<iterations;++k)
        {
            derivative*=1.5*(1-u*u);
            u*=1.5-.5*u*u;
        }
        return .5*(1-u);
    };
    for(std::size_t i=0;i<r.size();++i) if(r[i]<nearest+partition_width)
    {
        double w=1;
        double unused;
        for(std::size_t j=0;j<r.size();++j) if(i!=j && r[j]<r[i]+partition_width)
            w*=factor(r[i]-r[j],unused);
        weights[i]=w;
        total+=w;
    }
    const double own=weights[0]/total;
    if(grad) for(std::size_t i=0;i<r.size();++i) if(weights[i])
    {
        double adj=((i==0)-own)*weights[i]/total;
        for(std::size_t j=0;j<r.size();++j) if(i!=j && r[j]<r[i]+partition_width)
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

struct Switch
{
    double value;
    double slope;
};

// Evaluate the small tail directly to keep both the value and slope
// continuous near saturation. The SSF switch is also used for the taper.
#ifdef __CUDACC__
__host__ __device__
#endif
inline Switch smooth_switch(double u, Partition kind)
{
    const double x = std::abs(u);
    if (x >= 1.) return {u < 0. ? 1. : 0., 0.};
    double tail = 1. - x;
    double slope = -.5;
    if (kind == Partition::ssf)
    {
        const double v = 1. - x * x;
        slope = -35. / 32. * v * v * v;
        tail = tail * tail * tail * tail * (16 + x * (29 + x * (20 + 5 * x))) / 32;
    }
    else
    {
        const int iterations = kind == Partition::becke2 ? 2 : 3;
        for (int k = 0; k < iterations; ++k)
        {
            slope *= 1.5 * tail * (2 - tail);
            tail *= .5 * tail * (3 - tail);
        }
        tail *= .5;
    }
    return {u < 0. ? 1. - tail : tail, slope};
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline Switch pair_switch(double mu, double adjustment, Partition kind)
{
    const double width = kind == Partition::ssf ? .64 : 1.;
    const double u = (mu + adjustment * (1 - mu * mu)) / width;
    Switch factor = smooth_switch(u, kind);
    factor.slope *= (1 - 2 * adjustment * mu) / width;
    return factor;
}

inline double bragg_adjustment(double bi, double bj)
{
    const double a = .25 * (bj / bi - bi / bj);
    return std::max(-.5, std::min(.5, a));
}
}
#endif
