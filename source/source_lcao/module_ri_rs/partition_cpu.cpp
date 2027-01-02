#include "rirs_cpu_backend.h"
#include "partition_kernel.h"

namespace rirs
{
namespace
{
using namespace becke_detail;
constexpr int point_chunk = 128;
struct LocalForceAdd
{
    void operator()(double* out, double value) const { *out += value; }
};

double becke_weight(const QuadPoint& quad_pt, const std::vector<BeckeSite>& sites, double radius,
              std::vector<BeckeTerm>& terms, double seed, double* forces, int stress)
{
    const BeckeSite& origin = sites.front();
    const double own = site_distance(quad_pt,origin);
    if (own >= radius) return 0.;
    terms.clear();
    for (int j = 0; j < int(sites.size()); ++j)
    {
        const BeckeSite& site = sites[j];
        const double r = site_distance(quad_pt,site);
        if (r >= radius) continue;
        const Switch fade = partition_taper(r,radius);
        terms.push_back({r,fade,0.,j});
    }
    const int count = terms.size();
    double total = 0.;
    for (BeckeTerm& term_i : terms)
    {
        term_i.product = term_i.taper.value;
        for (const BeckeTerm& term_j : terms)
        {
            if (term_i.id == term_j.id) continue;
            const double inv = inverse_bond(sites[term_i.id],sites[term_j.id]);
            term_i.product *= pair_factor(term_i,term_j,inv).value;
            if (!term_i.product) break;
        }
        total += term_i.product;
    }
    if (!terms.front().product) return 0.;
    if (forces && seed)
    {
        const LocalForceAdd add_force;
        const BeckeTerm* terms_ptr = terms.data();
        const BeckeSite* sites_ptr = sites.data();
        for (int i = 1; i < count; ++i)
            becke_adjoint(i,count,terms_ptr,sites_ptr,quad_pt,total,seed,forces,stress,add_force);
    }
    return terms.front().product/total;
}
}

template<>
void becke_weights<CPU>(const PartitionSites& sites, QuadPoints& points)
{
    const std::vector<BeckeSite> centers = pack_sites(sites);
    const int n = dimension(points.size());
#pragma omp parallel
    {
        std::vector<BeckeTerm> terms;
        terms.reserve(centers.size());
#pragma omp for schedule(dynamic,point_chunk)
        for (int i = 0; i < n; ++i)
        {
            QuadPoint& quad_pt = points[i];
            constexpr double no_seed = 0.;
            const double w = becke_weight(quad_pt,centers,sites.radius,terms,no_seed,nullptr,no_virial);
            if (w <= min_becke_w) quad_pt.shell = dropped_shell;
            else quad_pt.quad_weight *= w;
        }
    }
    const QuadPoints::iterator end = std::remove_if(points.begin(),points.end(),
                                                    [](const QuadPoint& p) { return p.shell < 0; });
    points.erase(end,points.end());
}

template<>
void becke_forces<CPU>(const PartitionSites& sites, const QuadPoints& points,
                           const double* seed, RealArray& forces, int nat)
{
    const std::vector<BeckeSite> centers = pack_sites(sites);
    const int n = dimension(points.size());
    const int stress = forces.size() > size_t(3*nat) ? 3*nat : 0;
    const int workers = cpu::threads();
    const RealArray zero_force(forces.size());
    std::vector<RealArray> gradients(workers,zero_force);
#pragma omp parallel
    {
        std::vector<BeckeTerm> terms;
        terms.reserve(centers.size());
        RealArray& local = gradients[cpu::thread()];
#pragma omp for schedule(static,point_chunk)
        for (int i = 0; i < n; ++i)
            becke_weight(points[i],centers,sites.radius,terms,seed[i],local.data(),stress);
    }
    for (const RealArray& local : gradients)
        for (size_t i = 0; i < forces.size(); ++i) forces[i] += local[i];
}
}
