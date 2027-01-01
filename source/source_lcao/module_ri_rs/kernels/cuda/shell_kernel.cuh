#ifndef ABACUS_RIRS_SHELL_KERNEL_CUH
#define ABACUS_RIRS_SHELL_KERNEL_CUH
#include "../../shell_kernel.h"
#include <cmath>

namespace rirs
{
namespace sparse
{
namespace shell_detail
{
/// Sum all BvK images in range. Reduce the negative energy derivative
/// before the atomics, keeping each image's own lever arm for strain.
template<bool gradient>
__global__ void green_pair(RadialGreen radial_green, const double* radial, const ShellNode* src_nodes, const ShellNode* dst_nodes,
                            int p, int q, int count, const Separation* images, bool far, double* kernel,
                            double* forces, int left, int right, int stress)
{
    const int i = int(blockIdx.x)*blockDim.x+threadIdx.x;
    const int j = int(blockIdx.y)*blockDim.y+threadIdx.y;
    const bool inside = i < p && j < q;
    const size_t id = size_t(p)*j+i;
    double sum = 0.;
    for (int n = 0; n < count; ++n)
    {
        PairField pair_field{};
        const Separation separation = images[n];
        if (inside)
        {
            pair_field = screened_field<gradient>(radial_green,radial,src_nodes[i],dst_nodes[j],separation,far);
            sum += separation.scale*pair_field.value;
        }
        if (!gradient) continue;
        const double seed = inside ? -kernel[id] : 0.;
        const double delta[] = {separation.x,separation.y,separation.z};
        const double force[] = {pair_field.x,pair_field.y,pair_field.z};
        for (int k = 0; k < 3; ++k)
        {
            double v = seed*(separation.scale*force[k]+pair_field.value*separation.slope*delta[k]);
            for (int offset = warpSize/2; offset; offset /= 2)
                v += __shfl_down_sync(0xffffffffu,v,offset);
            if (threadIdx.x || !v) continue;
            if (left != right)
            {
                atomicAdd(forces+3*right+k,v);
                atomicAdd(forces+3*left+k,-v);
            }
            if (stress)
                for (int l = 0; l < 3; ++l) atomicAdd(forces+stress+3*k+l,v*delta[l]);
        }
    }
    if (inside && !gradient) kernel[id] = sum;
}
}
}
}
#endif
