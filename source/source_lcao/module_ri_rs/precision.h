#ifndef ABACUS_RIRS_PRECISION_H
#define ABACUS_RIRS_PRECISION_H
#include "source_base/constants.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace rirs
{
/// Upper bound in bohr on the Becke transition width for any pair of centres.
constexpr double partition_width = 2.5;

/// SSF tapers finite supports. Two Becke iterations split the weight of an atom pair.
enum class SwitchKind { ssf, becke2 };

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
inline Switch smooth_switch(double u, SwitchKind kind)
{
    const double x = std::abs(u);
    if (x >= 1.) return {u < 0. ? 1. : 0., 0.};
    double tail = 1. - x;
    double slope = -.5;
    if (kind == SwitchKind::ssf)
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
    constexpr double taper_parts = 11.;
    const double width = cutoff/taper_parts;
    return support_window(r,cutoff,width);
}

/// Radial and angular resolution and fractions of the orbital support.
struct GridRule
{
    double radial_step;
    int multipoles;
    int angular;
    int inner_rule;
    double domain_fraction;
    double share_fraction;
};

constexpr GridRule normal_rule = {.225, 8, 974, 110, .33, .82};
constexpr int max_multipoles = 11;

/// Products of two harmonics through order L require a Lebedev rule exact through 2L.
inline int lebedev_size(int order)
{
    static constexpr int points[] = {6,6,14,26,38,50,74,86,110,146,170,194};
    static_assert(sizeof(points) / sizeof(int) == max_multipoles + 1, "Missing shell quadrature rule");
    return points[order];
}

/// Screen atom pairs before building interaction blocks. Use the first whole
/// bohr where the squared screened kernel is at or below tolerance.
inline double screen_radius(double omega)
{
    constexpr double kernel_sq_tol = 1.e-6;
    constexpr double taper_width = 1.;
    constexpr double radius_step = 1.; // bohr
    double radius = taper_width;
    while (true)
    {
        const double wr = omega * radius;
        const double kernel = std::erfc(wr) / radius;
        if (kernel*kernel <= kernel_sq_tol) return radius;
        radius += radius_step;
    }
}

/// Numerical controls fixed for one geometry and shared by both SCF schedules.
struct FitOptions : GridRule
{
    double radius;
    const double taper = 1.;
    // Keep the semilocal density metric D + eta I fixed when refining the grid.
    const double floor = .003;
    const double ridge = 1.e-12;
    double gamma;
    const double boundary = 7.;
    const int far_order = 5;
    size_t cache_mb;

    // The pair window starts at the nominal support. Its transition spans
    // two percent of that support, independent of the point taper.
    static constexpr double pair_transition = .02;
    double pair_cutoff(double radius_i, double radius_j, int extra) const
    {
        // Span both partition transitions and one radial interval per
        // shared additional mode. A tighter preset can only extend it.
        const double extent = 2.*partition_width+normal_rule.radial_step*extra;
        const double nominal = domain_fraction*(radius_i+radius_j);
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
        constexpr int min_shell_l = 4;
        const double radial_bins = r/radial_step;
        const int order = std::ceil(radial_bins);
        const int sampled = std::max(min_shell_l,order);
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

    FitOptions(const std::string& preset, double omega, size_t cache) : cache_mb(cache)
    {
        constexpr GridRule fast   = {.235, 7,  770, 110, .33, .70};
        constexpr GridRule tight  = {.215, 9, 1454, 110, .39, .84};
        GridRule& rule = *this;
        if (preset == "fast") rule = fast;
        else if (preset == "normal") rule = normal_rule;
        else if (preset == "tight") rule = tight;
        else throw std::invalid_argument("Unknown RI-RS precision");
        radius = screen_radius(omega);
        constexpr double min_split = .7;
        constexpr double split_ratio = 2.;
        const double split = split_ratio*omega;
        gamma = std::max(min_split, split);
    }
};
}
}
#endif
