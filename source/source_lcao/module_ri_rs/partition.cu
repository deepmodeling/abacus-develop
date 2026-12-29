#include "partition.h"
#include "gpu.h"
#include <thrust/execution_policy.h>
#include <thrust/remove.h>

namespace rirs
{
namespace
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

__device__ double distance(double x, double y, double z)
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
__device__ Factor compare(const Competitor& i, const Competitor& j, double inv, Partition rule)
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

__device__ double inverse_bond(const Site& a, const Site& b, Partition rule)
{
    if (rule == Partition::distance) return 0.;
    return 1./distance(a.x-b.x,a.y-b.y,a.z-b.z);
}

/// Each lane gathers both directed factors for one centre. Express all
/// forces relative to image zero, so translations cancel even for aliases.
__device__ void pullback(int i, int count, const Competitor* list, const Site* sites, Partition rule,
                         const ShellPoint& q, double total, double seed, double* forces, int stress)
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
            atomicAdd(forces+3*center.owner+k,v);
            atomicAdd(forces+3*origin.owner+k,-v);
        }
        if (stress)
            for (int l = 0; l < 3; ++l) atomicAdd(forces+stress+3*k+l,v*arm[l]);
    }
}

constexpr int warps = 4;
constexpr unsigned mask = 0xffffffffu;

/// One warp per point, with a bounded scratch slab shared across launches.
__global__ void partition(int n, ShellPoint* points, int m, const Site* sites, Partition rule, double radius,
                          Competitor* scratch, const double* seed, double* forces, int stress)
{
    const int p = blockIdx.x*warps+threadIdx.y;
    if (p >= n) return;
    const int lane = threadIdx.x;
    Competitor* list = scratch+size_t(p)*m;
    const ShellPoint q = points[p];
    const Site origin = sites[0];
    const double own = distance(q.x-origin.x,q.y-origin.y,q.z-origin.z);
    const bool fixed = rule == Partition::distance;
    const double bound = fixed ? own+2.*partition_width : radius;
    int count = 0;
    for (int start = 0; start < m; start += warpSize)
    {
        const int j = start+lane;
        const Site s = j < m ? sites[j] : origin;
        const double r = distance(q.x-s.x,q.y-s.y,q.z-s.z);
        if (__any_sync(mask,fixed ? own >= r+partition_width : own >= radius))
        {
            if (!lane) points[p].shell = -1;
            return;
        }
        const bool keep = j < m && r < bound;
        const unsigned active = __ballot_sync(mask,keep);
        if (keep)
        {
            const int pos = count+__popc(active & ((1u<<lane)-1));
            const Switch fade = fixed ? Switch{1.,0.} : partition_taper(r,radius);
            list[pos] = {r,fade,0.,j};
        }
        count += __popc(active);
    }
    __syncwarp();
    double total = 0.;
    for (int i = lane; i < count; i += warpSize)
    {
        const Competitor a = list[i];
        const Site s = sites[a.id];
        double product = a.taper.value;
        for (int j = 0; j < count && product; ++j)
        {
            if (i == j) continue;
            const Competitor b = list[j];
            const double inv = inverse_bond(s,sites[b.id],rule);
            product *= compare(a,b,inv,rule).value;
        }
        list[i].product = product;
        total += product;
    }
    for (int d = warpSize/2; d; d /= 2) total += __shfl_xor_sync(mask,total,d);
    __syncwarp();
    const double w = list[0].product ? list[0].product/total : 0.;
    if (seed)
    {
        if (w)
            for (int i = lane+1; i < count; i += warpSize)
                pullback(i,count,list,sites,rule,q,total,seed[p],forces,stress);
    }
    else if (!lane)
    {
        if (w <= 1.e-15) points[p].shell = -1;
        else points[p].measure *= w;
    }
}

void launch(const PartitionSites& sites, ShellPoint* points, int n, const double* seed, double* forces, int stress)
{
    std::vector<Site> centers;
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        const Point& s = sites.centers[i];
        centers.push_back({s.x,s.y,s.z,sites.owners[i]});
    }
    Buffer atoms;
    Buffer slab;
    const Site* device = upload_records(atoms,centers);
    const int m = dimension(centers.size());
    constexpr int bytes = 16<<20;
    const int capacity = std::max(1,int(bytes/(sizeof(Competitor)*m)));
    const int tile = std::min(n,capacity);
    slab.reserve(size_t(tile)*m*sizeof(Competitor)/sizeof(double));
    Competitor* scratch = reinterpret_cast<Competitor*>(slab.data);
    const dim3 threads(32,warps);
    for (int first = 0; first < n; first += tile)
    {
        const int length = std::min(tile,n-first);
        const double* bar = seed ? seed+first : nullptr;
        partition<<<(length+warps-1)/warps,threads>>>(length,points+first,m,device,sites.kind,sites.radius,
                                                       scratch,bar,forces,stress);
    }
    distributed::check(cudaGetLastError(),"RI-RS partition");
}

struct Discard
{
    __host__ __device__ bool operator()(const ShellPoint& q) const { return q.shell < 0; }
};
}

void partition_weights(const PartitionSites& sites, FinePoints& points)
{
    Buffer buffer;
    ShellPoint* cloud = upload_records(buffer,points);
    const int n = dimension(points.size());
    launch(sites,cloud,n,nullptr,nullptr,0);
    ShellPoint* end = thrust::remove_if(thrust::device,cloud,cloud+n,Discard());
    points.resize(end-cloud);
    distributed::download(points.data(),cloud,points.size());
}

void partition_forces(const PartitionSites& sites, const FinePoints& points, const double* seed, Row& forces, int nat)
{
    Buffer buffer;
    Buffer gradient;
    gradient.load(forces);
    ShellPoint* cloud = upload_records(buffer,points);
    const int n = dimension(points.size());
    const int stress = forces.size() > size_t(3*nat) ? 3*nat : 0;
    launch(sites,cloud,n,seed,gradient.data,stress);
    distributed::download(forces.data(),gradient.data,forces.size());
}
}
