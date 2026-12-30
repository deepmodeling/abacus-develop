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
struct Field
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
};

#ifdef __CUDACC__
__host__ __device__
#endif
inline RadialSpline radial_spline(const RadialGreen& g, const double* table, const ShellNode& s,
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
    const int width = 2*(g.order+1);
    const double* row = table + (s.shell*g.samples+bin)*width;
    return {row,width,r,inv,rho,u,v,a,b,c,d};
}

/// Symmetric angular projection of the radial Green function. The source
/// radius is a shell index, while the observation point can move freely.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline Field radial_field(const RadialGreen& g, const double* table, const ShellNode& s,
                          double x, double y, double z)
{
    const RadialSpline spline = radial_spline(g,table,s,x,y,z);
    const double inv = spline.inv;
    const double rho = spline.rho;
    const double mu = (x*s.x+y*s.y+z*s.z)*inv/rho;
    double value = 0.;
    double dr = 0.;
    double angle = 0.;
    double prev = 0.;
    double p = 1.;
    double dp = 0.;
    double last = 0.;
    for (int l = 0; l <= s.order; ++l)
    {
        const double radial = spline.value(l);
        value += p*radial;
        const double reciprocal = 1./(l+1.);
        if (gradient)
        {
            const double u = spline.u;
            const double v = spline.v;
            const double* f = spline.row+2*l;
            const double f0 = f[0];
            const double f1 = f[spline.width];
            const double m0 = f[1];
            const double m1 = f[spline.width+1];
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
    const double angular = spline.r > 0. ? angle*inv/rho : spline.row[3]/(rho*g.spacing);
    return {value, radial*x+angular*s.x, radial*y+angular*s.y, radial*z+angular*s.z};
}

/// Separated equivalent charges are confined inside half the inner
/// matching radius, so their direct erfc interaction has no coincidence.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline Field smooth_field(const RadialGreen& g, const ShellNode& s, const ShellNode& t,
                          const Separation& h, bool far)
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
    return {smooth,x*slope,y*slope,z*slope};
}

/// Combine the smooth interaction with both orientations of the near-field projection.
template<bool gradient>
#ifdef __CUDACC__
__host__ __device__
#endif
inline Field screened_field(const RadialGreen& g, const double* radial, const ShellNode& s,
                            const ShellNode& t, const Separation& h, bool far)
{
    const Field f = smooth_field<gradient>(g,s,t,h,far);
    if (far) return f;
    const Field a = radial_field<gradient>(g,radial,s,h.x+t.x,h.y+t.y,h.z+t.z);
    const Field b = radial_field<gradient>(g,radial,t,s.x-h.x,s.y-h.y,s.z-h.z);
    return {f.value+.5*(a.value+b.value), f.x+.5*(a.x-b.x),
            f.y+.5*(a.y-b.y), f.z+.5*(a.z-b.z)};
}
}
}
}
#endif
