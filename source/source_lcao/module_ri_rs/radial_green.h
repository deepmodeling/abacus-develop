#ifndef ABACUS_RIRS_RADIAL_GREEN_H
#define ABACUS_RIRS_RADIAL_GREEN_H
#include "sparse_ao.h"
#include "source_base/module_math/math_lebedev_laikov.h"
#include "source_base/constants.h"
#include "source_base/vector3.h"
#include "source_base/module_math/math_integral.h"

namespace rirs
{
namespace sparse
{
/// Coordinates relative to one nucleus. Shell indices start at zero.
struct ShellNode
{
    double x;
    double y;
    double z;
    int shell;
    int order;
};

/// Image separation R_D - R_C in bohr, with a differentiable range window.
struct Separation
{
    double x;
    double y;
    double z;
    double scale;
    double slope;
};

/// One-dimensional radial Green coefficients for the Legendre addition theorem.
struct RadialGreen
{
    int shells;
    int order;
    int samples;
    double step;
    double spacing;
    double omega;
    double gamma;
};


/// Enforce exact integration of a constant charge against every retained
/// harmonic. A 50-point Lebedev rule ends at degree 11.
inline int angular_size_for_order(int order)
{
    constexpr int minimum[] = {6,6,6,6,14,14,26,26,38,38,50,50,74,74,86,86,110,110};
    if (order < 1 || order >= int(sizeof(minimum)/sizeof(int)))
        throw std::invalid_argument("Invalid HSE harmonic order");
    return minimum[order];
}

/// Integrate the short-range Green function against a local polynomial
/// interpolant of each radial density. The angular change of variable
/// d = |r-s| + 2 min(r,s) u cancels the pole exactly, since
/// d(cos theta) = -d dd/(rs). Split every radial interval at s=r.
class ScreenedPoisson
{
    static constexpr int degree = 10;
    static constexpr int angular = 32;
    static constexpr int radial = 12;
    const RadialGreen& g;
    double unit[angular];
    double weight[angular];
    double node[radial];
    double measure[radial];

    void moments(double r, double s, Row& values) const
    {
        std::fill(values.begin(),values.end(),0.);
        const double h = std::max(r,s);
        const double b = std::min(r,s);
        const double ratio = b/h;
        const double dh = r > s ? 1. : 0.;
        const double db = 1.-dh;
        const double dx = (db-dh*ratio)/h;
        const double gamma = g.gamma;
        const double prefactor = 2.*gamma/std::sqrt(M_PI);
        for (int i = 0; i < angular; ++i)
        {
            const double v = 2.*unit[i]-1.;
            const double t = gamma*(h+b*v);
            const double c = 1.-2.*unit[i]*(1.-(1.-unit[i])*ratio);
            const double dc = 2.*unit[i]*(1.-unit[i])*dx;
            const double f = weight[i]*std::erfc(t)/h;
            const double df = -(dh*f+weight[i]*prefactor*std::exp(-t*t)*(dh+db*v))/h;
            double p = 1.;
            double dp = 0.;
            double prev = 0.;
            double last = 0.;
            for (int l = 0; l <= g.order; ++l)
            {
                values[2*l] += f*p;
                values[2*l+1] += df*p+f*dp;
                const double next = ((2*l+1)*c*p-l*prev)/(l+1);
                const double slope = ((2*l+1)*(dc*p+c*dp)-l*last)/(l+1);
                prev = p;
                last = dp;
                p = next;
                dp = slope;
            }
        }
    }

    /// Negative radii reflect through the nucleus with parity (-1)^l.
    /// Fold the interpolation weights back onto sampled r_i^2 dr charges.
    void segment(double r, double a, double b, int first, Row& values, double* out) const
    {
        const int width = 2*(g.order+1);
        for (int i = 0; i < radial; ++i)
        {
            const double s = a+(b-a)*node[i];
            if (g.gamma*std::abs(s-r) > 6.) continue;
            moments(r,s,values);
            const double u = s/g.step-.5-first;
            const double dv = s*s*(b-a)*measure[i]/g.step;
            for (int j = 0; j < degree; ++j)
            {
                const int index = first+j;
                const int shell = index < 0 ? -1-index : index;
                if (shell >= g.shells) continue;
                const double rho = (shell+.5)*g.step;
                double w = dv/(rho*rho);
                for (int k = 0; k < degree; ++k)
                    if (k != j) w *= (u-k)/(j-k);
                double* column = out+size_t(shell)*g.samples*width;
                for (int l = 0; l <= g.order; ++l)
                {
                    const double f = (2*l+1)*w;
                    column[2*l] += f*values[2*l];
                    column[2*l+1] += f*values[2*l+1]*g.spacing;
                    if (index < 0) w = -w;
                }
            }
        }
    }

  public:
    explicit ScreenedPoisson(const RadialGreen& grid) : g(grid)
    {
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(0.,1.,angular,unit,weight);
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(0.,1.,radial,node,measure);
    }

    void sample(int j, double* out) const
    {
        const double r = j*g.spacing;
        Row values(2*(g.order+1));
        double a = 0.;
        for (int i = 0; i < g.shells+degree/2; ++i)
        {
            const double b = (i+.5)*g.step;
            const int first = i-degree/2;
            if (r > a && r < b)
            {
                segment(r,a,r,first,values,out);
                segment(r,r,b,first,values,out);
            }
            else segment(r,a,b,first,values,out);
            a = b;
        }
    }
};

/// Tabulate the screened radial potentials for all shell multipoles.
inline Row radial_coefficients(const RadialGreen& g)
{
    const int width = 2*(g.order+1);
    Row coefficients(size_t(g.shells)*g.samples*width);
    const ScreenedPoisson integral(g);
#pragma omp parallel for schedule(dynamic)
    for (int j = 0; j < g.samples; ++j)
    {
        double* table = coefficients.data()+j*width;
        integral.sample(j,table);
    }
    return coefficients;
}
/// Two radii reproduce the regular solid harmonics and their r^2 moments.
/// Angular reconstruction uses the addition theorem on an exact 2L rule.
class EquivalentShells
{
    int degree;
    Row weights;
    double inner;
    double outer;
  public:
    std::vector<ShellNode> nodes;
    EquivalentShells(int l, double boundary) : degree(l)
    {
        constexpr int orders[] = {6,6,14,26,38,50,74,86,110,146,170,194};
        if (l < 1 || l >= int(sizeof(orders)/sizeof(int)))
            throw std::invalid_argument("Invalid far-field multipoles");
        const int count = orders[l];
        ModuleBase::Lebedev_laikov_grid rule(count);
        rule.generate_grid_points();
        outer = .40*boundary;
        inner = .50*outer;
        for (double radius : {inner,outer})
            for (int j = 0; j < count; ++j)
            {
                const ModuleBase::Vector3<double> u = radius*rule.get_grid_coor()[j];
                nodes.push_back({u.x,u.y,u.z,-1});
                weights.push_back(rule.get_weight()[j]/(4.*M_PI));
            }
    }

    Row projection(const std::vector<ShellNode>& shell) const
    {
        Row matrix(nodes.size()*shell.size());
#pragma omp parallel for schedule(static)
        for (size_t j = 0; j < nodes.size(); ++j)
        {
            const ShellNode& t = nodes[j];
            const bool first = j < nodes.size()/2;
            const double b = first ? inner : outer;
            const double a = first ? outer : inner;
            for (size_t i = 0; i < shell.size(); ++i)
            {
                const ShellNode& s = shell[i];
                const double r2 = s.x*s.x+s.y*s.y+s.z*s.z;
                const double v = (s.x*t.x+s.y*t.y+s.z*t.z)/(b*b);
                const double u = r2/(b*b);
                double prev = 0.;
                double term = 1.;
                double sum = 1.;
                for (int l = 1; l <= degree; ++l)
                {
                    const double next = ((2*l-1)*v*term-(l-1)*u*prev)/l;
                    sum += (2*l+1)*next;
                    prev = term;
                    term = next;
                }
                matrix[j*shell.size()+i] = weights[j]*sum*(r2-a*a)/(b*b-a*a);
            }
        }
        return matrix;
    }
};
}
}
#endif
