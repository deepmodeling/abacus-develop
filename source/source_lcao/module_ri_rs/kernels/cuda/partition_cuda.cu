#include "../../partition_kernel.h"
#include "rirs_cuda_backend.h"
#include <thrust/execution_policy.h>
#include <thrust/remove.h>

namespace rirs
{
namespace
{
using namespace becke_detail;
struct ForceAtomicAdd
{
    __device__ void operator()(double* out, double value) const { atomicAdd(out,value); }
};

constexpr int warps = 4;
constexpr unsigned mask = 0xffffffffu;

/// One warp per point, with a bounded scratch slab shared across launches.
__global__ void becke_kernel(int n, QuadPoint* points, int m, const BeckeSite* sites, double radius,
                          BeckeTerm* scratch, const double* seed, double* forces, int stress)
{
    const int ipt = blockIdx.x*warps+threadIdx.y;
    if (ipt >= n) return;
    const int lane = threadIdx.x;
    BeckeTerm* terms = scratch+size_t(ipt)*m;
    const QuadPoint quad_pt = points[ipt];
    const BeckeSite origin = sites[0];
    const double own = site_distance(quad_pt,origin);
    if (own >= radius)
    {
        if (!lane) points[ipt].shell = dropped_shell;
        return;
    }
    int count = 0;
    for (int first_site = 0; first_site < m; first_site += warpSize)
    {
        const int j = first_site+lane;
        const BeckeSite site = j < m ? sites[j] : origin;
        const double r = site_distance(quad_pt,site);
        const bool keep = j < m && r < radius;
        const unsigned active = __ballot_sync(mask,keep);
        if (keep)
        {
            const unsigned prior_lanes = active & ((1u<<lane)-1);
            const int pos = count+__popc(prior_lanes);
            const Switch fade = partition_taper(r,radius);
            terms[pos] = {r,fade,0.,j};
        }
        count += __popc(active);
    }
    __syncwarp();
    double total = 0.;
    for (int i = lane; i < count; i += warpSize)
    {
        const BeckeTerm term_i = terms[i];
        const BeckeSite site = sites[term_i.id];
        double product = term_i.taper.value;
        for (int j = 0; j < count && product; ++j)
        {
            if (i == j) continue;
            const BeckeTerm term_j = terms[j];
            const double inv = inverse_bond(site,sites[term_j.id]);
            product *= pair_factor(term_i,term_j,inv).value;
        }
        terms[i].product = product;
        total += product;
    }
    for (int d = warpSize/2; d; d /= 2) total += __shfl_xor_sync(mask,total,d);
    __syncwarp();
    const double w = terms[0].product ? terms[0].product/total : 0.;
    if (seed)
    {
        if (!w) return;
        const ForceAtomicAdd add_force;
        for (int i = lane+1; i < count; i += warpSize)
            becke_adjoint(i,count,terms,sites,quad_pt,total,seed[ipt],forces,stress,add_force);
    }
    else if (!lane)
    {
        if (w <= min_becke_w) points[ipt].shell = dropped_shell;
        else points[ipt].quad_weight *= w;
    }
}

void run_becke(const PartitionSites& sites, QuadPoint* points, int n, const double* seed, double* forces, int stress)
{
    const std::vector<BeckeSite> centers = pack_sites(sites);
    Buffer atoms;
    Buffer slab;
    const BeckeSite* device = upload_records(atoms,centers);
    const int m = dimension(centers.size());
    constexpr int scratch_bytes = 16<<20;
    constexpr int min_points = 1;
    const int slab_points = scratch_bytes/(sizeof(BeckeTerm)*m);
    const int capacity = std::max(min_points,slab_points);
    const int tile = std::min(n,capacity);
    const size_t slab_elems = size_t(tile)*m*sizeof(BeckeTerm)/sizeof(double);
    slab.reserve(slab_elems);
    BeckeTerm* scratch = reinterpret_cast<BeckeTerm*>(slab.ptr);
    constexpr int warp_width = 32;
    const dim3 threads(warp_width,warps);
    for (int first = 0; first < n; first += tile)
    {
        const int remaining = n-first;
        const int length = std::min(tile,remaining);
        const double* bar = seed ? seed+first : nullptr;
        const int groups = (length+warps-1)/warps;
        QuadPoint* point_band = points+first;
        becke_kernel<<<groups,threads>>>(length,point_band,m,device,sites.radius,scratch,bar,forces,stress);
    }
    const cudaError_t status = cudaGetLastError();
    distributed::check(status,"RI-RS partition");
}

struct DropPoint
{
    __host__ __device__ bool operator()(const QuadPoint& quad_pt) const { return quad_pt.shell < 0; }
};
}

template<>
void becke_weights<Cuda>(const PartitionSites& sites, QuadPoints& points)
{
    Buffer buffer;
    QuadPoint* cloud = upload_records(buffer,points);
    const int n = dimension(points.size());
    run_becke(sites,cloud,n,nullptr,nullptr,no_virial);
    QuadPoint* end = cloud+n;
    const DropPoint drop;
    QuadPoint* kept = thrust::remove_if(thrust::device,cloud,end,drop);
    const size_t npoints = kept-cloud;
    points.resize(npoints);
    distributed::download(points.data(),cloud,points.size());
}

template<>
void becke_forces<Cuda>(const PartitionSites& sites, const QuadPoints& points, const double* seed, RealArray& forces, int nat)
{
    Buffer buffer;
    Buffer gradient;
    gradient.load(forces);
    QuadPoint* cloud = upload_records(buffer,points);
    const int n = dimension(points.size());
    const int stress = forces.size() > size_t(3*nat) ? 3*nat : 0;
    run_becke(sites,cloud,n,seed,gradient.ptr,stress);
    distributed::download(forces.data(),gradient.ptr,forces.size());
}
}
