#ifndef RIRS_GAMMA_WAVES_H
#define RIRS_GAMMA_WAVES_H

#include "matrix_extent.h"
#include "range_split.h"
#include "source_base/math_sphbes.h"
#include "source_base/ylm.h"
#include <array>
#include <limits>
#include <sstream>

namespace rirs
{
using GammaWaves=ReciprocalSphere::Waves;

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
        const int end = int(cutoff/spacing)+3;
        if (end<=begin) return;
        table.resize(end);
        #pragma omp parallel for schedule(dynamic)
        for (int bin=begin; bin<end; ++bin)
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
                        table[bin].push_back(4*M_PI*sum/3);
                        table[bin].push_back(4*M_PI*slope/3);
                    }
        }
    }
};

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
    const RangeSplit split;
    const bool strain;
    const bool half;
    int lmax = 0;
    std::vector<Harmonic> harmonics;
    std::vector<int> initial;

    template<class Basis>
    GammaProjector(const GammaWaves& q, const GammaRadials& radial, double v, double screen,
                   bool differentiate, bool half_sphere, const Basis& basis)
        : GammaProjector(q,radial,v,screened_metric(screen),differentiate,half_sphere,basis)
    {
    }

    static RangeSplit screened_metric(double omega)
    {
        if (!(omega>0.)) throw std::invalid_argument("expected positive screened exchange omega");
        RangeSplit kernel;
        kernel.omega=omega;
        return kernel;
    }

    template<class Basis>
    GammaProjector(const GammaWaves& q, const GammaRadials& radial, double v, const RangeSplit& kernel,
                   bool differentiate, bool half_sphere, const Basis& basis)
        : waves(q), radials(radial), volume(v), split(kernel), strain(differentiate), half(half_sphere)
    {
        ModuleBase::Ylm::set_coefficients();
        int shell = 0;
        for (const typename Basis::value_type& type:basis)
        {
            const int start = dimension(harmonics.size());
            initial.push_back(start);
            lmax = std::max(lmax,int(type.size())-1);
            for (int l=0; l<int(type.size()); ++l)
                for (size_t f=0; f<type[l].size(); ++f,++shell)
                    for (int j=0; j<=2*l; ++j)
                        harmonics.push_back({l,l*l+j,shell});
        }

    }

    int stride() const { return dimension(3+(strain ? 4 : 1)*harmonics.size()); }

    // Pack G, screened amplitudes and optionally the three Cartesian
    // derivatives. G.R stays invariant at fixed fractional coordinates.
    void operator()(double* out, size_t k) const
    {
        const double q2 = waves.vectors[k].norm2();
        const double multiplicity = half && q2 ? 2. : 1.;
        double kernel = split.zero.value;
        double logk = 0.;
        if (split.omega>0.)
        {
            const CoulombWave screened = short_range(q2,split.omega);
            kernel = screened.value;
            logk = screened.slope/kernel;
        }
        else if (q2)
        {
            kernel = 4*M_PI/q2;
            logk = -1./q2;
        }
        const double scale = std::sqrt(multiplicity*kernel/volume);
        const double slope = scale*logk;
        amplitudes(out,k,scale,slope);
    }

    void amplitudes(double* out, size_t k, double scale, double slope) const
    {
        const Point& q = waves.vectors[k];
        const double norm = q.norm();
        const Point unit = norm ? q*(1./norm) : Point(0,0,1);
        const int channels=(lmax+1)*(lmax+1);
        thread_local Row scratch;
        scratch.resize(size_t(4)*channels);
        double* y=scratch.data();
        double* dy=y+channels;
        ModuleBase::Ylm::grad_rl_sph_harm(lmax,unit.x,unit.y,unit.z,y,dy);
        const double h = GammaRadials::spacing;
        const int bin = int(norm/h);
        const double v = norm/h-bin;
        const Row& lo = radials.table[bin];
        const Row& hi = radials.table[bin+1];
        for (int i=0; i<3; ++i) out[i] = q[i];
        const int width = harmonics.size();
        double u = 0;
        double du = 0;
        for (int i=0; i<width; ++i)
        {
            const Harmonic& f = harmonics[i];
            if (f.lm==f.l*f.l)
            {
                const size_t j = size_t(2)*f.radial;
                u = (1-v)*(1-v)*((1+2*v)*lo[j]+h*v*lo[j+1])
                    +v*v*((3-2*v)*hi[j]+h*(v-1)*hi[j+1]);
                if (strain)
                    du = scale*(6*v*(1-v)*(hi[j]-lo[j])/h
                                +(1-v)*(1-3*v)*lo[j+1]+v*(3*v-2)*hi[j+1]);
            }
            const double value = u*y[f.lm];
            out[3+i] = scale*value;
            if (!strain) continue;
            for (int axis=0; axis<3; ++axis)
            {
                const double angular = dy[3*f.lm+axis]-f.l*y[f.lm]*unit[axis];
                out[3+i+size_t(axis+1)*width] = norm ? du*y[f.lm]*unit[axis]
                    +scale*u*angular/norm+value*slope*q[axis] : 0.;
            }
        }
    }
};
}
#endif
