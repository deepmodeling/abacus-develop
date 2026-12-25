#ifndef ABACUS_RIRS_QUADRATURE_H
#define ABACUS_RIRS_QUADRATURE_H

#include "config.h"
#include "distribution.h"
#include "source_base/constants.h"
#include "source_base/element_name.h"
#include "source_base/math_lebedev_laikov.h"
#include "source_base/vector3.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rirs
{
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
        const int iterations = kind == Partition::becke2 ? 2 : 3;
        for (int k = 0; k < iterations; ++k)
        {
            slope *= 1.5 * tail * (2 - tail);
            tail *= .5 * tail * (3 - tail);
        }
        tail *= .5;
    }
    return {u < 0. ? 1. - tail : tail, slope};
}

// The shortest separation from an extended source is r - R_source.
// Include the taper within the requested number of screening lengths.
// Match the odd Simpson grid of cal_orbs_ccp.
inline double screened_mesh_ratio(int nr, double dr, double omega, double lengths)
{
    if (nr < 1 || !(dr > 0.) || !(omega > 0.) || !(lengths > .4))
        throw std::invalid_argument("invalid RI-RS screened radial extent");
    const double increment = lengths / (omega * dr);
    const double intervals = std::ceil(increment);
    if (!(intervals > 0.) || intervals > INT_MAX - 2. - nr)
        throw std::invalid_argument("unrepresentable RI-RS screened radial extent");
    const int total = (nr + static_cast<int>(intervals)) | 1;
    return (total + .25) / nr;
}

inline void taper_auxiliary(double gap, double width, double& value, double& slope)
{
    if (gap >= width) return;
    const double x = 1. - 2. * gap / width;
    const Switch window = smooth_switch(x, Partition::ssf);
    slope = window.value * slope + (2. / width) * window.slope * value;
    value *= window.value;
}

inline void smooth_auxiliary(double gap, double& value, double& slope)
{
    taper_auxiliary(gap, .5, value, slope);
}

// PySCF pyscf/data/radii.py BRAGG (JCP 41, 3199), H through Lr in angstrom.
// element_name starts at H, so omit PySCF's ghost-atom entry.
inline double bragg_bohr(const std::string& element)
{
    static const double angstrom[] = {
        0.35, 1.40, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 1.50,
        1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80, 2.20, 1.80,
        1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35,
        1.30, 1.25, 1.15, 1.15, 1.15, 1.90, 2.35, 2.00, 1.80, 1.55,
        1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55, 1.45,
        1.45, 1.40, 1.40, 2.10, 2.60, 2.15, 1.95, 1.85, 1.85, 1.85,
        1.85, 1.85, 1.85, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
        1.75, 1.55, 1.45, 1.35, 1.35, 1.30, 1.35, 1.35, 1.35, 1.50,
        1.90, 1.80, 1.60, 1.90, 1.45, 2.10, 1.80, 2.15, 1.95, 1.80,
        1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
        1.75, 1.75, 1.75};
    const std::vector<std::string>& symbols = ModuleBase::element_name;
    const std::vector<std::string>::const_iterator it = std::find(symbols.begin(), symbols.end(), element);
    const size_t index = it - symbols.begin();
    if (it == symbols.end() || index >= sizeof(angstrom) / sizeof(angstrom[0]))
        throw std::invalid_argument("missing RI-RS Bragg radius for " + element);
    return angstrom[index] / ModuleBase::BOHR_TO_A;
}

// Fixed reduced-radius bands. No dependence on neighbors or partition weights.
inline int angular_size(double rho, int peak)
{
    const bool fine = peak == 1202;
    if (rho < (fine ? 0.40 : 0.45)) return 110;
    if (rho < (fine ? 0.59 : 0.68)) return fine ? 434 : 302;
    if (rho < (fine ? 4.05 : 3.95)) return peak;
    if (rho < (fine ? 4.60 : 4.80)) return 434;
    return 302;
}

struct RadialShell
{
    double radius;
    double dr;
    int first;
    int count;
    const ModuleBase::Lebedev_laikov_grid* rule;
};

// Finite intervals for the Treutler-Ahlrichs M4 and Mura-Knowles maps.
// Both use t = t_max sin^2(theta/2), with t_max fixed by the orbital
// cutoff. The quadrature excludes both endpoints. Scales are in bohr.
class RadialMap
{
    double scale = 0.;
    double upper = 1.;
    int mapping;
    double extent;

    double mapped(double t, double& derivative) const
    {
        if (mapping == GridPlan::mk)
        {
            const double cube = t * t * t;
            derivative = 3 * scale * t * t / (1 - cube);
            const double negative_cube = -cube;
            return -scale * std::log1p(negative_cube);
        }
        const double negative_t = -t;
        const double log = -std::log1p(negative_t);
        const double x = 2 * t;
        const double prefactor = scale * std::pow(x, 0.6);
        derivative = prefactor * (0.6 * log / t + 1 / (1 - t));
        return prefactor * log;
    }

  public:
    RadialMap(int map, double radius, double bragg) : mapping(map), extent(radius)
    {
        if (map == GridPlan::cosine || map == GridPlan::quadratic) return;
        if (!(bragg > 0.)) throw std::invalid_argument("missing radial scale");
        if (map == GridPlan::mk)
        {
            // alpha = 5.20 bohr at the Si Bragg radius.
            scale = 2.5 * bragg;
            const double exponent = -extent / scale;
            const double cube = -std::expm1(exponent);
            upper = std::cbrt(cube);
            return;
        }
        scale = bragg / std::log(2.);
        double lower = 0.;
        for (int i = 0; i < 54; ++i)
        {
            const double mid = (lower + upper) * .5;
            double derivative;
            if (mapped(mid, derivative) < extent) lower = mid;
            else upper = mid;
        }
    }

    void shell(int j, int nr, double& r, double& dr) const
    {
        if (mapping == GridPlan::quadratic)
        {
            const double v = (j + .5) / nr;
            r = extent * v * v;
            dr = 2 * extent * v / nr;
            return;
        }
        const double u = M_PI * (j + .5) / nr;
        if (mapping == GridPlan::cosine)
        {
            r = 0.5 * extent * (1 - std::cos(u));
            dr = 0.5 * extent * M_PI * std::sin(u) / nr;
            return;
        }
        const double half = u * .5;
        const double sine = std::sin(half);
        const double t = upper * sine * sine;
        double derivative;
        r = mapped(t, derivative);
        dr = derivative * .5 * upper * M_PI * std::sin(u) / nr;
    }
};

// The same ordered list drives direct samples and every translated site.
// Lebedev_laikov_grid owns raw arrays, so never copy a rule.
class RadialShells
{
    using Rule = ModuleBase::Lebedev_laikov_grid;
    std::map<int, std::unique_ptr<Rule>> rules;
    std::vector<RadialShell> shells;
    int total = 0;

  public:
    RadialShells(const GridPlan& plan, double extent, double bragg)
    {
        const double scale = bragg * plan.radial_scale;
        const double band_radius = bragg * plan.band_scale;
        if (plan.pruned && (!(band_radius > 0.) || !std::isfinite(band_radius)))
            throw std::invalid_argument("invalid RI-RS angular band scale");
        const RadialMap radial(plan.map, extent, scale);
        for (int j = 0; j < plan.nr; ++j)
        {
            double r;
            double dr;
            radial.shell(j, plan.nr, r, dr);
            if (!std::isfinite(r) || !std::isfinite(dr) || dr <= 0. || r > extent)
                throw std::invalid_argument("unrepresentable RI-RS radial scale");
            const double rho = plan.pruned ? r / band_radius : 0.;
            const int count = plan.pruned ? angular_size(rho, plan.na) : plan.na;
            std::unique_ptr<Rule>& rule = rules[count];
            if (!rule)
            {
                rule.reset(new Rule(count));
                rule->generate_grid_points();
            }
            shells.push_back({r, dr, total, count, rule.get()});
            const size_t next = size_t(total) + count;
            total = dimension(next);
        }
    }

    int size() const { return total; }
    const RadialShell& operator[](int j) const { return shells[j]; }

    std::vector<double> offsets() const
    {
        const size_t coordinates = size_t(3) * total;
        std::vector<double> xyz(coordinates);
        for (const RadialShell& shell : shells)
            for (int k = 0; k < shell.count; ++k)
            {
                const ModuleBase::Vector3<double> d = shell.radius * shell.rule->get_grid_coor()[k];
                double* q = xyz.data() + size_t(3) * (shell.first + k);
                q[0] = d.x;
                q[1] = d.y;
                q[2] = d.z;
            }
        return xyz;
    }
};
} // namespace rirs
#endif
