#ifndef ABACUS_RIRS_SHELL_KERNEL_H
#define ABACUS_RIRS_SHELL_KERNEL_H
#include "radial_green.h"
#include <cmath>

namespace rirs
{
namespace sparse
{
namespace shell_detail
{
/// Potential and derivative with respect to a rigid centre separation.
struct PairField
{
    double value;
    double x;
    double y;
    double z;
};

/// Cubic Hermite interpolation shared by all angles of one source shell.
struct RadialSpline
{
    const double* row;
    int width;
    double r;
    double inv;
    double rho;
    double u;
    double v;
    double a;
    double b;
    double c;
    double d;

#ifdef __CUDACC__
    __host__ __device__
#endif
    double value(int l) const
    {
        const double* f = row+2*l;
        return a*f[0]+b*f[width]+c*f[1]+d*f[width+1];
    }

#ifdef __CUDACC__
    __host__ __device__
#endif
    double slope(int l) const
    {
        const double* f = row+2*l;
        return 6.*u*v*(f[width]-f[0])+v*(1.-3.*u)*f[1]+u*(3.*u-2.)*f[width+1];
    }

#ifdef __CUDACC__
    __host__ __device__
#endif
    double dipole_slope() const
    {
        constexpr int dipole = 1;
        return row[2*dipole+1];
    }
};

#ifdef __CUDACC__
__host__ __device__
#endif
inline RadialSpline radial_spline(const RadialGreen& green, const double* table, const ShellNode& source,
                                  double x, double y, double z)
{
    const double r2 = x*x+y*y+z*z;
    const double r = sqrt(r2);
    const double target = r/green.spacing;
    const int bin = int(target);
    const double u = target-bin;
    const double v = 1.-u;
    const double a = v*v*(1.+2.*u);
    const double b = u*u*(1.+2.*v);
    const double c = u*v*v;
    const double d = -u*u*v;
    const double rho = (source.shell+.5)*green.step;
    const double inv = r > 0. ? 1./r : 0.;
    const int width = 2*(green.order+1);
    const double* row = table + (source.shell*green.samples+bin)*width;
    return {row,width,r,inv,rho,u,v,a,b,c,d};
}

/// Symmetric angular projection of the radial Green function. The source
/// radius is a shell index, while the observation point can move freely.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline PairField radial_field(const RadialGreen& green, const double* table, const ShellNode& source,
                          double x, double y, double z)
{
    const RadialSpline spline = radial_spline(green,table,source,x,y,z);
    const double inv = spline.inv;
    const double rho = spline.rho;
    const double mu = (x*source.x+y*source.y+z*source.z)*inv/rho;
    double value = 0.;
    double dr = 0.;
    double angle = 0.;
    double prev = 0.;
    double p = 1.;
    double dp = 0.;
    double dp_prev = 0.;
    for (int l = 0; l <= source.order; ++l)
    {
        const double radial = spline.value(l);
        value += p*radial;
        const double reciprocal = 1./(l+1.);
        if (gradient)
        {
            dr += p*spline.slope(l);
            angle += dp*radial;
            const double next = ((2*l+1)*(p+mu*dp)-l*dp_prev)*reciprocal;
            dp_prev = dp;
            dp = next;
        }
        const double next = ((2*l+1)*mu*p-l*prev)*reciprocal;
        prev = p;
        p = next;
    }
    const double radial = (dr/green.spacing-angle*mu*inv)*inv;
    const double angular = spline.r > 0. ? angle*inv/rho : spline.dipole_slope()/(rho*green.spacing);
    return {value, radial*x+angular*source.x, radial*y+angular*source.y, radial*z+angular*source.z};
}

/// Separated equivalent charges are confined inside half the inner
/// matching radius, so their direct erfc interaction has no coincidence.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline PairField smooth_field(const RadialGreen& green, const ShellNode& source, const ShellNode& target,
                          const Separation& h, bool far)
{
    const double x = h.x+target.x-source.x;
    const double y = h.y+target.y-source.y;
    const double z = h.z+target.z-source.z;
    const double r2 = x*x+y*y+z*z;
    const double r = sqrt(r2);
    const double wr = green.omega*r;
    const double gr = green.gamma*r;
    const double c = green.two_inv_sqrtpi;
    const double exp_wr = -wr*wr;
    constexpr double series_cut = .001;
    if (far)
    {
        const double value = erfc(wr)/r;
        const double slope = gradient ? -(value+c*green.omega*exp(exp_wr))/r2 : 0.;
        return {value,x*slope,y*slope,z*slope};
    }
    double smooth;
    double slope = 0.;
    if (gr < series_cut)
    {
        const double cubic = green.gamma*green.gamma*green.gamma-green.omega*green.omega*green.omega;
        const double fifth = green.gamma*gr*gr*gr*gr-green.omega*wr*wr*wr*wr;
        smooth = c*(green.gamma-green.omega-r2*cubic/3.+fifth*.1);
        if (gradient) slope = c*(-2.*cubic/3.+(r2 ? .4*fifth/r2 : 0.));
    }
    else
    {
        smooth = (erfc(wr)-erfc(gr))/r;
        const double exp_gr = -gr*gr;
        if (gradient) slope = (c*(green.gamma*exp(exp_gr)-green.omega*exp(exp_wr))-smooth)/r2;
    }
    return {smooth,x*slope,y*slope,z*slope};
}

/// Combine the smooth interaction with both orientations of the near-field projection.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline PairField screened_field(const RadialGreen& green, const double* radial, const ShellNode& source,
                            const ShellNode& target, const Separation& h, bool far)
{
    const PairField smooth = smooth_field<gradient>(green,source,target,h,far);
    if (far) return smooth;
    const double tx = h.x+target.x;
    const double ty = h.y+target.y;
    const double tz = h.z+target.z;
    const double sx = source.x-h.x;
    const double sy = source.y-h.y;
    const double sz = source.z-h.z;
    const PairField forward = radial_field<gradient>(green,radial,source,tx,ty,tz);
    const PairField reverse = radial_field<gradient>(green,radial,target,sx,sy,sz);
    return {smooth.value+.5*(forward.value+reverse.value), smooth.x+.5*(forward.x-reverse.x),
            smooth.y+.5*(forward.y-reverse.y), smooth.z+.5*(forward.z-reverse.z)};
}
}
}
}
#endif
