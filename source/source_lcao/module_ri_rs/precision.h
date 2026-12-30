#ifndef ABACUS_RIRS_PRECISION_H
#define ABACUS_RIRS_PRECISION_H
#include "source_base/constants.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace rirs
{
constexpr double partition_width = 2.5;

/// Smooth atomic partition and the interaction cutoff.
enum class Partition { ssf, becke2 };

/// Value and derivative with respect to the switch argument.
struct Switch
{
    double value;
    double slope;
};

// Evaluate the small tail directly to keep both the value and slope
// continuous near saturation. The SSF switch is also used for the taper.
#ifdef __CUDACC__
__host__ __device__
#endif
inline Switch smooth_switch(double u, Partition kind)
{
    const double x = std::abs(u);
    if (x >= 1.) return {u < 0. ? 1. : 0., 0.};
    double tail = 1. - x;
    double slope = -.5;
    if (kind == Partition::ssf)
    {
        const double v = 1. - x * x;
        slope = -35. / 32. * v * v * v;
        tail = tail * tail * tail * tail * (16 + x * (29 + x * (20 + 5 * x))) / 32;
    }
    else
    {
        constexpr int iterations = 2;
        for (int k = 0; k < iterations; ++k)
        {
            slope *= 1.5 * tail * (2 - tail);
            tail *= .5 * tail * (3 - tail);
        }
        tail *= .5;
    }
    return {u < 0. ? 1. - tail : tail, slope};
}


namespace sparse
{
// A plain polynomial leaves the ridge-dominated part of the fit in a
// very narrow boundary layer. Spread it over log(s) down to sqrt(1e-12).
inline Switch support_window(double r, double cutoff, double width)
{
    constexpr double span = 15.;
    const double t = (cutoff-r)/width;
    if (t >= 1.) return {1.,0.};
    if (t <= 0.) return {0.,0.};
    const double x = span*t*t*(3.-2.*t);
    const double slope = -6.*span*t*(1.-t)/width;
    const double normalization = 1./std::sinh(span);
    return {normalization*std::sinh(x),normalization*std::cosh(x)*slope};
}

inline Switch support_window(double r, double cutoff)
{
    const double width = cutoff/11.;
    return support_window(r,cutoff,width);
}

/// Radial and angular resolution, fractions of the orbital support and density regularization.
struct Resolution
{
    double radial_step;
    int multipoles;
    int angular;
    int inner_rule;
    double domain_fraction;
    double share_fraction;
    double floor;
};

constexpr Resolution normal_resolution = {.225, 8,  974, 110, .33, .82, .003};
constexpr int max_multipoles = 11;

/// Choose the first whole bohr where the squared screened kernel is below tolerance.
inline double interaction_radius(double omega)
{
    constexpr double squared_tolerance = 1.e-6;
    constexpr double taper_width = 1.;
    double radius = taper_width;
    while (true)
    {
        const double kernel = std::erfc(omega * radius) / radius;
        if (kernel*kernel <= squared_tolerance) return radius;
        radius += 1.;
    }
}

/// Numerical controls fixed for one geometry and shared by both SCF schedules.
struct StaticOptions : Resolution
{
    double radius;
    const double taper = 1.;
    const double ridge = 1.e-12;
    double gamma;
    const double boundary = 7.;
    const int far_order = 5;
    size_t cache_mb;

    // The pair window starts at the nominal support. Its transition spans
    // two percent of that support, independent of the point taper.
    static constexpr double pair_transition = .02;
    double pair_cutoff(double a, double b, int extra) const
    {
        // Span both partition transitions and one radial interval per
        // shared additional mode. A tighter preset can only extend it.
        const double extent = 2.*partition_width+normal_resolution.radial_step*extra;
        const double nominal = domain_fraction*(a+b);
        const double support = std::max(nominal,extent);
        return (1.+pair_transition)*support;
    }

    static Switch pair_window(double distance, double reach)
    {
        const double width = reach*pair_transition/(1.+pair_transition);
        return support_window(distance,reach,width);
    }

    // A shell of radius r has angular half-wavelength pi*r/l. Use pi*dr
    // for the projection and a surface area dr^2 per fine quadrature node.
    int shell_limit(int extra) const
    {
        const int order = multipoles+extra;
        return std::min(max_multipoles,order);
    }

    int shell_order(double r, int extra) const
    {
        const int order = std::ceil(r/radial_step);
        const int sampled = std::max(4,order);
        const int limit = shell_limit(extra);
        return std::min(limit,sampled);
    }

    int shell_points(double r) const
    {
        // Positive-weight Lebedev rules between the preset bounds.
        constexpr int sizes[] = {110, 146, 170, 194, 302, 350, 434, 590, 770, 974, 1202};
        const double shells = r / radial_step;
        const double count = ModuleBase::FOUR_PI * shells * shells;
        for (int n : sizes)
        {
            if (n >= angular) break;
            if (n >= inner_rule && n >= count) return n;
        }
        return angular;
    }

    StaticOptions(const std::string& preset, double omega, size_t cache) : cache_mb(cache)
    {
        constexpr Resolution fast   = {.235, 7,  770, 110, .33, .70, .003};
        constexpr Resolution tight  = {.215, 9, 1454, 110, .39, .84, .006};
        Resolution& rule = *this;
        if (preset == "fast") rule = fast;
        else if (preset == "normal") rule = normal_resolution;
        else if (preset == "tight") rule = tight;
        else throw std::invalid_argument("Unknown RI-RS precision");
        radius = interaction_radius(omega);
        constexpr double min_split = .7;
        gamma = std::max(min_split, 2.*omega);
    }
};
}
}
#endif
