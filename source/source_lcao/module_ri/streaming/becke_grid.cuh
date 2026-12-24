#ifndef ABACUS_RIRS_BECKE_GRID_CUH
#define ABACUS_RIRS_BECKE_GRID_CUH

#include "becke_grid.h"
#include "becke_response.h"
#include "sampling_grid.h"
#include <cub/block/block_scan.cuh>

namespace rirs
{
struct BeckeImage
{
    double x;
    double y;
    double z;
    double distance;
    Switch taper;
    double product;
    int atom;
};

__device__ inline double image_distance(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

__device__ inline double becke_factor(const BeckeImage& other, const Switch& pair)
{
    return (1. - other.taper.value) + other.taper.value * pair.value;
}

__device__ inline void add_warp_force(double* component, double value)
{
    for (int offset = 16; offset; offset /= 2)
        value += __shfl_down_sync(0xffffffff, value, offset);
    if (!(threadIdx.x % 32) && value) atomicAdd(component, value);
}

// Gather both directed factors of each pair. For equal radii mu_ji = -mu_ij.
// Evaluate each small tail directly, never by subtracting its complement.
__device__ inline void becke_gradient(const BeckeImage* sites, int count, int i,
                                      const double* q, double* force)
{
    const BeckeImage a = sites[i];
    double radial = a.product ? a.product * a.taper.slope / a.taper.value : 0.;
    for (int j = 0; j < count; ++j)
    {
        const BeckeImage b = sites[j];
        if (i == j || (!a.product && !b.product)) continue;
        const double x = b.x - a.x;
        const double y = b.y - a.y;
        const double z = b.z - a.z;
        const double inv = 1. / image_distance(x, y, z);
        const double mu = (a.distance - b.distance) * inv;
        const double reverse = -mu;
        const Switch ab = smooth_switch(mu, Partition::becke2);
        const Switch ba = smooth_switch(reverse, Partition::becke2);
        const double forward_bar = a.product ? a.product / becke_factor(b, ab) : 0.;
        const double reverse_bar = b.product ? b.product / becke_factor(a, ba) : 0.;
        radial += reverse_bar * (ba.value - 1.) * a.taper.slope;
        const double c = (forward_bar * b.taper.value - reverse_bar * a.taper.value) * ab.slope * inv;
        radial += c;
        const double bond = mu * c * inv;
        force[0] -= x * bond;
        force[1] -= y * bond;
        force[2] -= z * bond;
    }
    if (a.distance > 1.e-14)
    {
        const double scale = radial / a.distance;
        force[0] += (q[0] - a.x) * scale;
        force[1] += (q[1] - a.y) * scale;
        force[2] += (q[2] - a.z) * scale;
    }
}

// One block per point, with a stable compaction of the images in its sphere.
// For a value pass, return only the normalized weight. On the reverse pass
// q[3] includes the quadrature measure and the normalized weight.
template<bool response>
__global__ void becke_points(double radius, int stride, int strain_offset, const double* centers,
                             const double* points, const double* bars, double* output)
{
    const int point = blockIdx.x;
    const double* q = points + size_t(4) * point;
    const double* site = centers + 2 * (point / stride);
    const int images = int(site[1]);
    const double weighted = response ? q[3] * bars[point] : 1.;
    if (!images || !weighted) return;
    const double* origin = centers + size_t(site[0]);
    const double ox = q[0] - origin[0];
    const double oy = q[1] - origin[1];
    const double oz = q[2] - origin[2];
    if (image_distance(ox, oy, oz) >= radius)
    {
        if (!response && !threadIdx.x) output[point] = 0.;
        return;
    }
    using Scan = cub::BlockScan<int, 128>;
    __shared__ Scan::TempStorage scan;
    __shared__ BeckeImage sites[becke_image_limit];
    __shared__ double total;
    int count = 0;
    const double inv_radius = 8. / radius;
    for (int first = 0; first < images; first += blockDim.x)
    {
        const int j = first + threadIdx.x;
        const double* p = origin + 4 * j;
        double d = radius;
        if (j < images)
        {
            const double x = q[0] - p[0];
            const double y = q[1] - p[1];
            const double z = q[2] - p[2];
            d = image_distance(x, y, z);
        }
        const int inside = d < radius;
        int offset;
        int kept;
        Scan(scan).ExclusiveSum(inside, offset, kept);
        if (inside)
        {
            const double u = d * inv_radius - 7.;
            Switch taper = smooth_switch(u, Partition::ssf);
            taper.slope *= inv_radius;
            sites[count + offset] = {p[0], p[1], p[2], d, taper, 0., int(p[3])};
        }
        count += kept;
        __syncthreads();
    }
    for (int i = threadIdx.x; i < count; i += blockDim.x)
    {
        const BeckeImage a = sites[i];
        double product = a.taper.value;
        for (int j = 0; j < count && product; ++j)
        {
            if (i == j) continue;
            const BeckeImage b = sites[j];
            const double x = b.x - a.x;
            const double y = b.y - a.y;
            const double z = b.z - a.z;
            const double inv = 1. / image_distance(x, y, z);
            const double mu = (a.distance - b.distance) * inv;
            const Switch pair = smooth_switch(mu, Partition::becke2);
            product *= becke_factor(b, pair);
        }
        sites[i].product = product;
    }
    __syncthreads();
    if (!threadIdx.x)
    {
        double sum = 0.;
        for (int i = 0; i < count; ++i) sum += sites[i].product;
        total = sites[0].product ? sum : 0.;
        if (!response) output[point] = sites[0].product ? sites[0].product / sum : 0.;
    }
    if (!response) return;
    __syncthreads();
    if (!total) return;
    for (int i = threadIdx.x; i < count; i += blockDim.x)
    {
        const double p = sites[i].product;
        if (p) sites[i].product = weighted * ((i == 0) - p / total);
    }
    __syncthreads();
    // Sum image forces about the moving origin. The origin's lever arm
    // vanishes. Images of the same atom still contribute to the virial.
    for (int first = 1; first < count; first += blockDim.x)
    {
        const int i = first + threadIdx.x;
        double force[3] = {};
        double bond[3] = {};
        if (i < count)
        {
            becke_gradient(sites, count, i, q, force);
            bond[0] = sites[i].x - origin[0];
            bond[1] = sites[i].y - origin[1];
            bond[2] = sites[i].z - origin[2];
        }
        for (int a = 0; a < 3; ++a)
        {
            if (i < count && force[a]) atomicAdd(output + 3 * sites[i].atom + a, force[a]);
            double* owner = output + 3 * sites[0].atom + a;
            const double opposite = -force[a];
            add_warp_force(owner, opposite);
            if (strain_offset)
                for (int b = 0; b < 3; ++b)
                {
                    double* moment = output + strain_offset + 3 * a + b;
                    const double virial = force[a] * bond[b];
                    add_warp_force(moment, virial);
                }
        }
    }
}

inline void finish_becke(const BeckeGrid& becke, const double* derivative, double* forces, double* strain)
{
    const size_t nf = 3 * becke.atoms;
    std::vector<double> folded(nf + (strain ? 9 : 0));
    const size_t bytes = folded.size() * sizeof(double);
    if (cudaMemcpy(folded.data(), derivative, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("RI-RS partition derivative");
    for (size_t i = 0; i < nf; ++i) forces[i] += folded[i];
    if (strain) for (size_t i = 0; i < 9; ++i) strain[i] += folded[nf + i];
}

extern "C" void becke_batch(double radius, int count, int strain_offset, const double* centers,
                            const double* points, const double* bars, double* output)
{
    if (!count) return;
    if (bars) becke_points<true><<<count, 128>>>(radius, count, strain_offset, centers, points, bars, output);
    else becke_points<false><<<count, 128>>>(radius, count, 0, centers, points, nullptr, output);
    sampling_check("RI-RS Becke partition");
}
}
#endif
