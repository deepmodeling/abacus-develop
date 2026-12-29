#ifndef ABACUS_RIRS_SHELL_KERNEL_CUH
#define ABACUS_RIRS_SHELL_KERNEL_CUH
#include "radial_green.h"
#include <cmath>

namespace rirs
{
namespace sparse
{
namespace
{
/// Potential and derivative with respect to a rigid centre separation.
struct Field
{
    double value;
    double x;
    double y;
    double z;
};

/// Symmetric angular projection of the radial Green function. The source
/// radius is a shell index, while the observation point can move freely.
template<bool gradient>
__device__ Field radial_field(const RadialGreen& g, const double* table, const ShellNode& s,
                              double x, double y, double z)
{
    const double r = sqrt(x*x+y*y+z*z);
    const double t = r/g.spacing;
    const int bin = int(t);
    const double u = t-bin;
    const double v = 1.-u;
    const double a = v*v*(1.+2.*u);
    const double b = u*u*(1.+2.*v);
    const double c = u*v*v;
    const double d = -u*u*v;
    const double rho = (s.shell+.5)*g.step;
    const double inv = r > 0. ? 1./r : 0.;
    const double mu = (x*s.x+y*s.y+z*s.z)*inv/rho;
    double value = 0.;
    double dr = 0.;
    double angle = 0.;
    double prev = 0.;
    double p = 1.;
    double dp = 0.;
    double last = 0.;
    const int width = 2*(g.order+1);
    const double* row = table + (s.shell*g.samples+bin)*width;
    for (int l = 0; l <= s.order; ++l)
    {
        const double f0 = row[2*l];
        const double f1 = row[width+2*l];
        const double m0 = row[2*l+1];
        const double m1 = row[width+2*l+1];
        const double radial = a*f0+b*f1+c*m0+d*m1;
        value += p*radial;
        const double reciprocal = 1./(l+1.);
        if (gradient)
        {
            const double slope = 6.*u*v*(f1-f0)+v*(1.-3.*u)*m0+u*(3.*u-2.)*m1;
            dr += p*slope;
            angle += dp*radial;
            const double next = ((2*l+1)*(p+mu*dp)-l*last)*reciprocal;
            last = dp;
            dp = next;
        }
        const double next = ((2*l+1)*mu*p-l*prev)*reciprocal;
        prev = p;
        p = next;
    }
    const double radial = (dr/g.spacing-angle*mu*inv)*inv;
    const double angular = r > 0. ? angle*inv/rho : row[3]/(rho*g.spacing);
    return {value, radial*x+angular*s.x, radial*y+angular*s.y, radial*z+angular*s.z};
}

/// Separated equivalent charges are confined inside half the inner
/// matching radius, so their direct erfc interaction has no coincidence.
template<bool gradient>
__device__ Field screened_field(const RadialGreen& g, const double* radial, const ShellNode& s,
                                const ShellNode& t, const Separation& h, bool far)
{
    const double x = h.x+t.x-s.x;
    const double y = h.y+t.y-s.y;
    const double z = h.z+t.z-s.z;
    const double r2 = x*x+y*y+z*z;
    const double r = sqrt(r2);
    const double wr = g.omega*r;
    const double gr = g.gamma*r;
    constexpr double c = 1.1283791670955125739;
    if (far)
    {
        const double value = erfc(wr)/r;
        const double slope = gradient ? -(value+c*g.omega*exp(-wr*wr))/r2 : 0.;
        return {value,x*slope,y*slope,z*slope};
    }
    double smooth;
    double slope = 0.;
    if (gr < .001)
    {
        const double cubic = g.gamma*g.gamma*g.gamma-g.omega*g.omega*g.omega;
        const double fifth = g.gamma*gr*gr*gr*gr-g.omega*wr*wr*wr*wr;
        smooth = c*(g.gamma-g.omega-r2*cubic/3.+fifth*.1);
        if (gradient) slope = c*(-2.*cubic/3.+(r2 ? .4*fifth/r2 : 0.));
    }
    else
    {
        smooth = (erfc(wr)-erfc(gr))/r;
        if (gradient) slope = (c*(g.gamma*exp(-gr*gr)-g.omega*exp(-wr*wr))-smooth)/r2;
    }
    const Field a = radial_field<gradient>(g,radial,s,h.x+t.x,h.y+t.y,h.z+t.z);
    const Field b = radial_field<gradient>(g,radial,t,s.x-h.x,s.y-h.y,s.z-h.z);
    return {smooth+.5*(a.value+b.value), x*slope+.5*(a.x-b.x),
            y*slope+.5*(a.y-b.y), z*slope+.5*(a.z-b.z)};
}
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
