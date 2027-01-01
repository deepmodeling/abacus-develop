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
__global__ void green_pair(RadialGreen g, const double* radial, const ShellNode* s, const ShellNode* t,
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
        Field f{};
        const Separation h = images[n];
        if (inside)
        {
            f = screened_field<gradient>(g,radial,s[i],t[j],h,far);
            sum += h.scale*f.value;
        }
        if (!gradient) continue;
        const double seed = inside ? -kernel[id] : 0.;
        const double delta[] = {h.x,h.y,h.z};
        const double force[] = {f.x,f.y,f.z};
        for (int k = 0; k < 3; ++k)
        {
            double v = seed*(h.scale*force[k]+f.value*h.slope*delta[k]);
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
