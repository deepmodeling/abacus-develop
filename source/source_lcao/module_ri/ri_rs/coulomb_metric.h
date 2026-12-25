#ifndef ABACUS_RIRS_COULOMB_METRIC_H
#define ABACUS_RIRS_COULOMB_METRIC_H

#include "sampling_points.h"
#include "distribution.h"
#include "source_base/math_sphbes.h"
#include "source_base/matrix3.h"
#include "source_base/ylm.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace rirs
{
// Limit the discarded fraction of each auxiliary function's Coulomb norm.
constexpr double default_g_tolerance = 1.e-10;
double radial_cutoff(const Row& psif, double dk, double omega, double tolerance);

template<class Aux>
double reciprocal_cutoff(const Aux& basis, double omega, double tolerance)
{
    if (!(tolerance > 0. && tolerance < 1.))
        throw std::invalid_argument("invalid RI-RS reciprocal tail tolerance");
    double radius = 0.;
    for (const typename Aux::value_type& species : basis)
        for (const typename Aux::value_type::value_type& channel : species)
            for (const typename Aux::value_type::value_type::value_type& f : channel)
            {
                const Row& psif = f.get_psif();
                const double dk = f.getDk();
                const double limit = psif.empty() ? f.getKcut() : radial_cutoff(psif, dk, omega, tolerance);
                radius = std::max(radius, limit);
            }
    if (!(radius > 0.) || !std::isfinite(radius))
        throw std::invalid_argument("invalid RI-RS Gmax");
    return radius;
}

template<class Aux>
double reciprocal_cutoff(const Aux& basis, double omega)
{
    return reciprocal_cutoff(basis, omega, default_g_tolerance);
}

// Clip in the reference cell to keep the same integer waves during strain.
struct ReciprocalSphere
{
    ModuleBase::Matrix3 reference;
    double radius = 0.;
    using Index = std::array<int, 3>;
    struct Waves
    {
        std::vector<Index> indices;
        Points vectors;
    };

    Waves enumerate(const ModuleBase::Matrix3& lattice, const Point& shift, bool half) const;
};

using GammaWaves = ReciprocalSphere::Waves;

struct CoulombWave
{
    double value;
    double slope; // derivative with respect to |G+q|^2
};

CoulombWave gaussian_interval(double q2, double start, double width);
CoulombWave short_range(double q2, double gamma);

struct CoulombZero
{
    double value = 0.;
    std::array<double, 9> strain{};
    void evaluate(const ModuleBase::Matrix3& lattice);
};

struct RangeSplit
{
    double split_gmax = 0.;
    double gamma = 0.;
    double omega = 0.;
    CoulombZero zero;
    CoulombWave complement(double q2) const;
};

// Hermite samples are independent of the volume, screening and individual
// wave directions. Build them once for the orbitals of this ionic step.
struct GammaRadials
{
    std::vector<Row> table;
    static constexpr double spacing = .003;

    template<class Basis>
    void build(const Basis& basis, double cutoff)
    {
        const int begin = dimension(table.size());
        if (!(cutoff >= 0.) || cutoff/spacing > INT_MAX-3)
            throw std::overflow_error("RI-RS reciprocal radial table exceeds INT_MAX bins");
        const int end = int(cutoff / spacing) + 3;
        if (end <= begin) return;
        table.resize(end);
        #pragma omp parallel for schedule(dynamic)
        for (int bin = begin; bin < end; ++bin)
        {
            for (const typename Basis::value_type& type:basis)
                for (int l=0; l<int(type.size()); ++l)
                    for (const typename Basis::value_type::value_type::value_type& f:type[l])
                    {
                        double sum = 0;
                        double slope = 0;
                        for (int j=0; j<f.getNr(); ++j)
                        {
                            const double r = f.getRadial(j);
                            const int weight = (j==0 || j==f.getNr()-1) ? 1 : (j%2 ? 4 : 2);
                            const double w = weight*f.getRab(j)*r*r*f.getPsi(j);
                            const double qr = spacing*bin*r;
                            sum += w*ModuleBase::Sphbes::sphbesj(l,qr);
                            slope += w*r*ModuleBase::Sphbes::dsphbesj(l,qr);
                        }
                        const double value = 4 * M_PI * sum / 3;
                        const double derivative = 4 * M_PI * slope / 3;
                        table[bin].push_back(value);
                        table[bin].push_back(derivative);
                    }
        }
    }

    // Both the metric and the complementary potential reuse the same radial bins.
    template<class Basis>
    GammaWaves sample(const Basis& basis, const ReciprocalSphere& sphere,
                      const ModuleBase::Matrix3& lattice, const Point& shift, bool half)
    {
        GammaWaves waves = sphere.enumerate(lattice, shift, half);
        if (waves.vectors.empty()) return waves;
        double max_square = 0.;
        for (const Point& q : waves.vectors)
        {
            const double square = q.norm2();
            max_square = std::max(square, max_square);
        }
        const double maximum = std::sqrt(max_square);
        build(basis, maximum);
        return waves;
    }
};

// Geometry and projection policy are selected once before the ionic step.
struct FourierOptions
{
    bool direct = false;
    bool anchored = false;
};

struct RadialTable
{
    RangeSplit split;
    ReciprocalSphere sphere;
    GammaRadials radial;
    FourierOptions projection;

    template<class Basis>
    GammaWaves sample(const Basis& basis, const ModuleBase::Matrix3& lattice, const Point& shift, bool half)
    {
        return radial.sample(basis, sphere, lattice, shift, half);
    }
};

// Each packet stores G+q, one amplitude per harmonic and optional Cartesian derivatives.
struct GammaProjector
{
    struct Harmonic
    {
        int l;
        int lm;
        int radial;
    };

    const GammaWaves& waves;
    const GammaRadials& radials;
    const double volume;
    RangeSplit split;
    const bool strain;
    const bool half;
    int lmax = 0;
    std::vector<Harmonic> harmonics;
    std::vector<int> initial;

    template<class Basis>
    GammaProjector(const GammaWaves& q, const GammaRadials& radial, double v, double screen,
                   bool differentiate, bool half_sphere, const Basis& basis)
        : waves(q), radials(radial), volume(v), strain(differentiate), half(half_sphere)
    {
        split = screened_metric(screen);
        index_basis(basis);
    }

    static RangeSplit screened_metric(double omega);

    template<class Basis>
    GammaProjector(const GammaWaves& q, const GammaRadials& radial, double v, const RangeSplit& kernel,
                   bool differentiate, bool half_sphere, const Basis& basis)
        : waves(q), radials(radial), volume(v), split(kernel), strain(differentiate), half(half_sphere)
    {
        index_basis(basis);
    }

    int stride() const
    {
        const size_t fields = strain ? 4 : 1;
        const size_t width = 3 + fields * harmonics.size();
        return dimension(width);
    }

    void describe(Row& columns, const Point& center, int atom, int type, int orbital, int part) const;
    void operator()(double* out, size_t k) const;
    void amplitudes(double* out, size_t k, double scale, double slope) const;

  private:
    template<class Basis>
    void index_basis(const Basis& basis)
    {
        ModuleBase::Ylm::set_coefficients();
        int shell = 0;
        for (const typename Basis::value_type& type : basis)
        {
            const int start = dimension(harmonics.size());
            initial.push_back(start);
            const int max_l = dimension(type.size()) - 1;
            lmax = std::max(lmax, max_l);
            for (int l = 0; l <= max_l; ++l)
                for (size_t f = 0; f < type[l].size(); ++f)
                {
                    for (int j = 0; j <= 2 * l; ++j)
                    {
                        const int lm = l * l + j;
                        harmonics.push_back({l, lm, shell});
                    }
                    ++shell;
                }
        }
    }
};
} // namespace rirs
#endif
