#ifndef RIRS_RANGE_SPLIT_H
#define RIRS_RANGE_SPLIT_H

#include "reciprocal.h"
#include <array>
#include <cmath>

namespace rirs
{
// Fourier coefficient (including 4 pi) and derivative w.r.t. |q|^2.
// For HSE the complement integrates exp(-t |q|^2) from 1/(4 gamma^2)
// to 1/(4 omega^2). Factor out the slower exponential before subtracting.
struct CoulombWave
{
    double value;
    double slope;
};

inline CoulombWave gaussian_interval(double q2, double start, double width)
{
    const double z = width*q2;
    const double amplitude = 4*M_PI*std::exp(-start*q2);
    const double integral = z == 0. ? width : -std::expm1(-z)/q2;
    double moment = 0.;
    if (z < 0.01)
        moment = width*width*(0.5-z*(1./3.-z*(1./8.-z*(1./30.-z*(1./144.-z/840.)))));
    else
        moment = (integral-width*std::exp(-z))/q2;
    return {amplitude*integral,-amplitude*(start*integral+moment)};
}

inline CoulombWave short_range(double q2, double gamma)
{
    const double width = 0.25/(gamma*gamma);
    return gaussian_interval(q2,0.,width);
}

struct CoulombZero
{
    double value = 0.;
    std::array<double,9> strain{};

    // Massidda's lambda -> 0 integral minus the nonzero reciprocal sum,
    // evaluated by Poisson summation on the Born-von Karman cell. The
    // Ewald parameter is arbitrary and held fixed when differentiating.
    void evaluate(const ModuleBase::Matrix3& lattice)
    {
        const double volume = std::abs(lattice.Det());
        const double eta = std::sqrt(M_PI)/std::cbrt(volume);
        const double alpha = 0.25/(eta*eta);
        const ModuleBase::Matrix3 dual = 2*M_PI*lattice.Inverse().Transpose();
        double local = 2*eta/std::sqrt(M_PI);
        strain.fill(0.);
        value = 4*M_PI*alpha;
        for (int space=0; space<2; ++space)
        {
            const ModuleBase::Matrix3& vectors = space ? dual : lattice;
            const double radius = space ? 14*eta : 7/eta;
            const ModuleBase::Matrix3 inverse = vectors.Inverse().Transpose();
            int bound[3];
            for (int i=0; i<3; ++i)
            {
                Point axis;
                axis[i] = 1.;
                const double n = (axis*inverse).norm()*radius;
                bound[i] = std::ceil(n);
            }
            for (int x=-bound[0]; x<=bound[0]; ++x)
                for (int y=-bound[1]; y<=bound[1]; ++y)
                    for (int z=-bound[2]; z<=bound[2]; ++z)
                    {
                        if (!x && !y && !z) continue;
                        const Point r = Point(x,y,z)*vectors;
                        const double r2 = r.norm2();
                        if (r2>radius*radius) continue;
                        double dyad = 0.;
                        if (space)
                        {
                            const double kernel = 4*M_PI*std::exp(-alpha*r2)/r2;
                            value -= kernel;
                            dyad = -2*kernel*(alpha+1/r2);
                        }
                        else
                        {
                            const double length = std::sqrt(r2);
                            const double potential = std::erfc(eta*length)/length;
                            local -= potential;
                            dyad = volume*(potential+2*eta*std::exp(-eta*eta*r2)/std::sqrt(M_PI))/r2;
                        }
                        for (int i=0; i<3; ++i)
                            for (int j=0; j<3; ++j)
                                strain[3*i+j] += dyad*r[i]*r[j];
                    }
        }
        value += volume*local;
        for (int i=0; i<3; ++i) strain[4*i] += volume*local;
    }
};

struct RangeSplit
{
    double gamma = 0.;
    double omega = 0.;
    CoulombZero zero;

    CoulombWave complement(double q2) const
    {
        const double start = 0.25/(gamma*gamma);
        if (omega>0.)
        {
            const double width = start*(gamma-omega)*(gamma+omega)/(omega*omega);
            return gaussian_interval(q2,start,width);
        }
        if (!q2) return {zero.value-4*M_PI*start,0.};
        const double amplitude = 4*M_PI*std::exp(-q2*start)/q2;
        return {amplitude,-amplitude*(start+1/q2)};
    }
};
}
#endif
