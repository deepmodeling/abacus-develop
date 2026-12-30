#include "cpu.h"
#include "partition_kernel.h"

namespace rirs
{
namespace
{
using namespace partition_detail;
struct LocalSum
{
    void operator()(double* out, double value) const { *out += value; }
};

double weight(const ShellPoint& q, const std::vector<Site>& sites, Partition rule, double radius,
              std::vector<Competitor>& list, double seed, double* forces, int stress)
{
    const Site& origin = sites.front();
    const double own = distance(q.x-origin.x,q.y-origin.y,q.z-origin.z);
    const bool fixed = rule == Partition::distance;
    if (!fixed && own >= radius) return 0.;
    const double bound = fixed ? own+2.*partition_width : radius;
    list.clear();
    for (int j = 0; j < int(sites.size()); ++j)
    {
        const Site& s = sites[j];
        const double r = distance(q.x-s.x,q.y-s.y,q.z-s.z);
        if (fixed && own >= r+partition_width) return 0.;
        if (r >= bound) continue;
        const Switch fade = fixed ? Switch{1.,0.} : partition_taper(r,radius);
        list.push_back({r,fade,0.,j});
    }
    const int count = list.size();
    double total = 0.;
    for (Competitor& a : list)
    {
        a.product = a.taper.value;
        for (const Competitor& b : list)
        {
            if (a.id == b.id) continue;
            const double inv = inverse_bond(sites[a.id],sites[b.id],rule);
            a.product *= compare(a,b,inv,rule).value;
            if (!a.product) break;
        }
        total += a.product;
    }
    if (!list.front().product) return 0.;
    if (forces && seed)
        for (int i = 1; i < count; ++i)
            pullback(i,count,list.data(),sites.data(),rule,q,total,seed,forces,stress,LocalSum());
    return list.front().product/total;
}
}

template<>
void partition_weights<CPU>(const PartitionSites& sites, FinePoints& points)
{
    const std::vector<Site> centers = pack_sites(sites);
    const int n = dimension(points.size());
#pragma omp parallel
    {
        std::vector<Competitor> list;
        list.reserve(centers.size());
#pragma omp for schedule(dynamic,128)
        for (int i = 0; i < n; ++i)
        {
            ShellPoint& q = points[i];
            const double w = weight(q,centers,sites.kind,sites.radius,list,0.,nullptr,0);
            if (w <= 1.e-15) q.shell = -1;
            else q.measure *= w;
        }
    }
    const FinePoints::iterator end = std::remove_if(points.begin(),points.end(),
                                                    [](const ShellPoint& p) { return p.shell < 0; });
    points.erase(end,points.end());
}

template<>
void partition_forces<CPU>(const PartitionSites& sites, const FinePoints& points,
                           const double* seed, Row& forces, int nat)
{
    const std::vector<Site> centers = pack_sites(sites);
    const int n = dimension(points.size());
    const int stress = forces.size() > size_t(3*nat) ? 3*nat : 0;
    std::vector<Row> gradients(cpu::threads(),Row(forces.size()));
#pragma omp parallel
    {
        std::vector<Competitor> list;
        list.reserve(centers.size());
        Row& local = gradients[cpu::thread()];
#pragma omp for schedule(static,128)
        for (int i = 0; i < n; ++i)
            weight(points[i],centers,sites.kind,sites.radius,list,seed[i],local.data(),stress);
    }
    for (const Row& local : gradients)
        for (size_t i = 0; i < forces.size(); ++i) forces[i] += local[i];
}
}
