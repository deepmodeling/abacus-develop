#ifndef ABACUS_RIRS_PARTITION_KERNEL_H
#define ABACUS_RIRS_PARTITION_KERNEL_H
#include "partition.h"

namespace rirs
{
namespace becke_detail
{
constexpr double min_becke_w = 1.e-15;
constexpr int dropped_shell = -1;
constexpr int no_virial = 0;
constexpr double inverse_width = 1. / partition_width;

/// Periodic image and the atom that receives its force.
struct BeckeSite
{
    double x;
    double y;
    double z;
    int owner;
};

/// One image's distance, support taper and product of pair weights at a grid point.
struct BeckeTerm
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
    const double r2 = x*x+y*y+z*z;
    return sqrt(r2);
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline double site_distance(const QuadPoint& point, const BeckeSite& site)
{
    const double dx = point.x-site.x;
    const double dy = point.y-site.y;
    const double dz = point.z-site.z;
    return distance(dx,dy,dz);
}

/// Directed pair weight, its slope in r_i - r_j and the radial contribution from j's taper.
struct PairFactor
{
    double value;
    double slope;
    double fade;
};

#ifdef __CUDACC__
__host__ __device__
#endif
inline PairFactor pair_factor(const BeckeTerm& i, const BeckeTerm& j, double inv)
{
    const double diff = i.r-j.r;
    const double mu = diff*inv;
    const Switch s = smooth_switch(mu,SwitchKind::becke2);
    const double value = becke_factor(j.taper,s);
    return {value,j.taper.value*s.slope*inv,(s.value-1.)*j.taper.slope};
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline double inverse_bond(const BeckeSite& site_i, const BeckeSite& site_j)
{
    const double dx = site_i.x-site_j.x;
    const double dy = site_i.y-site_j.y;
    const double dz = site_i.z-site_j.z;
    const double d = distance(dx,dy,dz);
    const double ratio = 1.+d*d*inverse_width*inverse_width;
    return sqrt(ratio)/d;
}

/// Gather both directed factors for one centre. Express all
/// forces relative to image zero, so translations cancel even for aliases.
template<class Add>
#ifdef __CUDACC__
__host__ __device__
#endif
inline void becke_adjoint(int i, int count, const BeckeTerm* list, const BeckeSite* sites,
                     const QuadPoint& quad_pt, double total, double seed, double* forces, int stress, Add add)
{
    constexpr double grad_dist_tol = 1.e-14; // bohr
    const BeckeTerm term_i = list[i];
    const BeckeSite center = sites[term_i.id];
    const BeckeSite origin = sites[0];
    const double ai = -seed*term_i.product/total;
    double dr = term_i.product ? ai*term_i.taper.slope/term_i.taper.value : 0.;
    double pair_force[3] = {};
    for (int j = 0; j < count; ++j)
    {
        const BeckeTerm term_j = list[j];
        if (j == i) continue;
        if (!term_i.product && !term_j.product) continue;
        const BeckeSite other = sites[term_j.id];
        const double inv = inverse_bond(center,other);
        const PairFactor ij = pair_factor(term_i,term_j,inv);
        const PairFactor ji = pair_factor(term_j,term_i,inv);
        const double aj = seed*((j == 0)-term_j.product/total);
        const double ci = term_i.product ? ai*ij.slope/ij.value : 0.;
        const double bj = term_j.product ? aj/ji.value : 0.;
        const double radial = ci-bj*ji.slope;
        dr += radial+bj*ji.fade;
        // -d log(sqrt(1/D^2+k^2)) / (D dD) = 1/(D^4 inv^2).
        const double scale = inv-inverse_width*inverse_width/inv;
        const double bond = (term_i.r-term_j.r)*scale*scale*radial;
        pair_force[0] += bond*(center.x-other.x);
        pair_force[1] += bond*(center.y-other.y);
        pair_force[2] += bond*(center.z-other.z);
    }
    const double arm[] = {center.x-origin.x,center.y-origin.y,center.z-origin.z};
    const double offset[] = {quad_pt.x-center.x,quad_pt.y-center.y,quad_pt.z-center.z};
    for (int k = 0; k < 3; ++k)
    {
        const double v = pair_force[k]+(term_i.r > grad_dist_tol ? dr*offset[k]/term_i.r : 0.);
        if (!v) continue;
        if (origin.owner != center.owner)
        {
            double* atom_force = forces+3*center.owner+k;
            double* host_force = forces+3*origin.owner+k;
            const double reaction = -v;
            add(atom_force,v);
            add(host_force,reaction);
        }
        if (stress)
            for (int l = 0; l < 3; ++l)
            {
                double* strain_grad = forces+stress+3*k+l;
                const double virial = v*arm[l];
                add(strain_grad,virial);
            }
    }
}

inline std::vector<BeckeSite> pack_sites(const PartitionSites& sites)
{
    std::vector<BeckeSite> centers;
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        const Vec3d& s = sites.centers[i];
        centers.push_back({s.x,s.y,s.z,sites.owners[i]});
    }
    return centers;
}
}
}
#endif
