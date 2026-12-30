#ifndef ABACUS_RIRS_PARTITION_KERNEL_H
#define ABACUS_RIRS_PARTITION_KERNEL_H
#include "partition.h"

namespace rirs
{
namespace partition_detail
{
struct Site
{
    double x;
    double y;
    double z;
    int owner;
};

struct Competitor
{
    double r;
    Switch taper;
    double product;
    int id;
};

#ifdef __CUDACC__
__host__ __device__
#endif
inline double distance(double x, double y, double z)
{
    return sqrt(x*x+y*y+z*z);
}

struct Factor
{
    double value;
    double slope;
    double fade;
};

/// Derivatives with respect to r_i-r_j and the taper of j respectively.
#ifdef __CUDACC__
__host__ __device__
#endif
inline Factor compare(const Competitor& i, const Competitor& j, double inv, Partition rule)
{
    const double diff = i.r-j.r;
    if (rule == Partition::distance)
    {
        if (diff <= -partition_width) return {1.,0.,0.};
        if (diff >= partition_width) return {0.,0.,0.};
        const Switch s = distance_switch<2>(diff);
        return {s.value,s.slope,0.};
    }
    const double mu = diff*inv;
    const Switch s = pair_switch(mu,0.,rule);
    const double value = becke_factor(j.taper,s);
    return {value,j.taper.value*s.slope*inv,(s.value-1.)*j.taper.slope};
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline double inverse_bond(const Site& a, const Site& b, Partition rule)
{
    if (rule == Partition::distance) return 0.;
    return 1./distance(a.x-b.x,a.y-b.y,a.z-b.z);
}

/// Gather both directed factors for one centre. Express all
/// forces relative to image zero, so translations cancel even for aliases.
template<class Add>
#ifdef __CUDACC__
__host__ __device__
#endif
inline void pullback(int i, int count, const Competitor* list, const Site* sites, Partition rule,
                         const ShellPoint& q, double total, double seed, double* forces, int stress, Add add)
{
    const Competitor a = list[i];
    const Site center = sites[a.id];
    const Site origin = sites[0];
    const double ai = -seed*a.product/total;
    double dr = a.product ? ai*a.taper.slope/a.taper.value : 0.;
    double f[3] = {};
    for (int j = 0; j < count; ++j)
    {
        const Competitor b = list[j];
        if (j == i || (!a.product && !b.product)) continue;
        const Site other = sites[b.id];
        const double inv = inverse_bond(center,other,rule);
        const Factor ij = compare(a,b,inv,rule);
        const Factor ji = compare(b,a,inv,rule);
        const double aj = seed*((j == 0)-b.product/total);
        const double ci = a.product ? ai*ij.slope/ij.value : 0.;
        const double bj = b.product ? aj/ji.value : 0.;
        const double radial = ci-bj*ji.slope;
        dr += radial+bj*ji.fade;
        const double bond = (a.r-b.r)*inv*inv*radial;
        f[0] += bond*(center.x-other.x);
        f[1] += bond*(center.y-other.y);
        f[2] += bond*(center.z-other.z);
    }
    const double arm[] = {center.x-origin.x,center.y-origin.y,center.z-origin.z};
    const double offset[] = {q.x-center.x,q.y-center.y,q.z-center.z};
    for (int k = 0; k < 3; ++k)
    {
        const double v = f[k]+(a.r > 1.e-14 ? dr*offset[k]/a.r : 0.);
        if (!v) continue;
        if (origin.owner != center.owner)
        {
            add(forces+3*center.owner+k,v);
            add(forces+3*origin.owner+k,-v);
        }
        if (stress)
            for (int l = 0; l < 3; ++l) add(forces+stress+3*k+l,v*arm[l]);
    }
}

inline std::vector<Site> pack_sites(const PartitionSites& sites)
{
    std::vector<Site> centers;
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        const Point& s = sites.centers[i];
        centers.push_back({s.x,s.y,s.z,sites.owners[i]});
    }
    return centers;
}
}
}
#endif
