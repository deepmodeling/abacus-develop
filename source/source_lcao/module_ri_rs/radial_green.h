#ifndef ABACUS_RIRS_RADIAL_GREEN_H
#define ABACUS_RIRS_RADIAL_GREEN_H
#include "precision.h"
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
    double two_inv_sqrtpi; // Host-derived erfc derivative factor, passed by value to CUDA.
};

inline double erf_prefactor()
{
    return 2. / std::sqrt(ModuleBase::PI);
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
    const RadialGreen& radial_grid;
    double unit[angular];
    double weight[angular];
    double node[radial];
    double measure[radial];

    void green_moments(double r, double s, RealArray& values) const
    {
        constexpr double zero = 0.;
        std::fill(values.begin(),values.end(),zero);
        const double r_max = std::max(r,s);
        const double r_min = std::min(r,s);
        const double ratio = r_min/r_max;
        const double dmax = r > s ? 1. : 0.;
        const double dmin = 1.-dmax;
        const double dx = (dmin-dmax*ratio)/r_max;
        const double gamma = radial_grid.gamma;
        const double prefactor = 2.*gamma/std::sqrt(ModuleBase::PI);
        for (int i = 0; i < angular; ++i)
        {
            const double v = 2.*unit[i]-1.;
            const double t = gamma*(r_max+r_min*v);
            const double c = 1.-2.*unit[i]*(1.-(1.-unit[i])*ratio);
            const double dc = 2.*unit[i]*(1.-unit[i])*dx;
            const double f = weight[i]*std::erfc(t)/r_max;
            const double exponent = -t*t;
            const double df = -(dmax*f+weight[i]*prefactor*std::exp(exponent)*(dmax+dmin*v))/r_max;
            double p = 1.;
            double dp = 0.;
            double prev = 0.;
            double dp_prev = 0.;
            for (int l = 0; l <= radial_grid.order; ++l)
            {
                values[2*l] += f*p;
                values[2*l+1] += df*p+f*dp;
                const double next = ((2*l+1)*c*p-l*prev)/(l+1);
                const double slope = ((2*l+1)*(dc*p+c*dp)-l*dp_prev)/(l+1);
                prev = p;
                dp_prev = dp;
                p = next;
                dp = slope;
            }
        }
    }

    /// Negative radii reflect through the nucleus with parity (-1)^l.
    /// Fold the interpolation weights back onto sampled r_i^2 dr charges.
    void integrate_span(double r, double r_lo, double r_hi, int first, RealArray& values, double* out) const
    {
        const int width = 2*(radial_grid.order+1);
        for (int i = 0; i < radial; ++i)
        {
            const double s = r_lo+(r_hi-r_lo)*node[i];
            constexpr double green_tail = 6.;
            const double separation = s-r;
            if (radial_grid.gamma*std::abs(separation) > green_tail) continue;
            green_moments(r,s,values);
            const double u = s/radial_grid.step-.5-first;
            const double dv = s*s*(r_hi-r_lo)*measure[i]/radial_grid.step;
            for (int j = 0; j < degree; ++j)
            {
                const int index = first+j;
                const int shell = index < 0 ? -1-index : index;
                if (shell >= radial_grid.shells) continue;
                const double rho = (shell+.5)*radial_grid.step;
                double w = dv/(rho*rho);
                for (int k = 0; k < degree; ++k)
                    if (k != j) w *= (u-k)/(j-k);
                double* column = out+size_t(shell)*radial_grid.samples*width;
                for (int l = 0; l <= radial_grid.order; ++l)
                {
                    const double f = (2*l+1)*w;
                    column[2*l] += f*values[2*l];
                    column[2*l+1] += f*values[2*l+1]*radial_grid.spacing;
                    if (index < 0) w = -w;
                }
            }
        }
    }

  public:
    explicit ScreenedPoisson(const RadialGreen& grid) : radial_grid(grid)
    {
        constexpr double unit_min = 0.;
        constexpr double unit_max = 1.;
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(unit_min,unit_max,angular,unit,weight);
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(unit_min,unit_max,radial,node,measure);
    }

    void sample_green(int j, double* out) const
    {
        const double r = j*radial_grid.spacing;
        const int width = 2*(radial_grid.order+1);
        RealArray values(width);
        double r_lo = 0.;
        for (int i = 0; i < radial_grid.shells+degree/2; ++i)
        {
            const double r_hi = (i+.5)*radial_grid.step;
            const int first = i-degree/2;
            if (r > r_lo && r < r_hi)
            {
                integrate_span(r,r_lo,r,first,values,out);
                integrate_span(r,r,r_hi,first,values,out);
            }
            else integrate_span(r,r_lo,r_hi,first,values,out);
            r_lo = r_hi;
        }
    }
};

/// Tabulate the screened radial potentials for all shell multipoles.
inline RealArray radial_coeffs(const RadialGreen& radial_grid)
{
    const int width = 2*(radial_grid.order+1);
    const size_t entries = size_t(radial_grid.shells)*radial_grid.samples*width;
    RealArray coefficients(entries);
    const ScreenedPoisson integral(radial_grid);
#pragma omp parallel for schedule(dynamic)
    for (int j = 0; j < radial_grid.samples; ++j)
    {
        double* table = coefficients.data()+j*width;
        integral.sample_green(j,table);
    }
    return coefficients;
}
/// Two radii reproduce the regular solid harmonics and their r^2 moments.
/// Angular reconstruction uses the addition theorem on an exact 2L rule.
class EquivShells
{
    int degree;
    RealArray weights;
    double inner;
    double outer;
  public:
    std::vector<ShellNode> nodes;
    EquivShells(int l, double boundary) : degree(l)
    {
        if (l < 1 || l > max_multipoles)
            throw std::invalid_argument("Invalid far-field multipoles");
        const int count = lebedev_size(l);
        ModuleBase::Lebedev_laikov_grid rule(count);
        rule.generate_grid_points();
        constexpr double outer_ratio = .40;
        constexpr double inner_ratio = .50;
        constexpr int equiv_shell = -1;
        outer = outer_ratio*boundary;
        inner = inner_ratio*outer;
        for (double radius : {inner,outer})
            for (int j = 0; j < count; ++j)
            {
                const ModuleBase::Vector3<double> u = radius*rule.get_grid_coor()[j];
                const double solid_angle = rule.get_weight()[j]/ModuleBase::FOUR_PI;
                nodes.push_back({u.x,u.y,u.z,equiv_shell});
                weights.push_back(solid_angle);
            }
    }

    RealArray projection(const std::vector<ShellNode>& shell) const
    {
        const size_t entries = nodes.size()*shell.size();
        RealArray matrix(entries);
#pragma omp parallel for schedule(static)
        for (size_t j = 0; j < nodes.size(); ++j)
        {
            const ShellNode& target_node = nodes[j];
            const bool first = j < nodes.size()/2;
            const double radius = first ? inner : outer;
            const double other_radius = first ? outer : inner;
            for (size_t i = 0; i < shell.size(); ++i)
            {
                const ShellNode& source_node = shell[i];
                const double r2 = source_node.x*source_node.x+source_node.y*source_node.y+source_node.z*source_node.z;
                const double v = (source_node.x*target_node.x+source_node.y*target_node.y+source_node.z*target_node.z)/(radius*radius);
                const double u = r2/(radius*radius);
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
                matrix[j*shell.size()+i] = weights[j]*sum*(r2-other_radius*other_radius)/(radius*radius-other_radius*other_radius);
            }
        }
        return matrix;
    }
};
}
}
#endif
