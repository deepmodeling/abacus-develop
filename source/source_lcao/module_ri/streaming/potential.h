#ifndef RIRS_POTENTIAL_H
#define RIRS_POTENTIAL_H

#include "potential_data.h"
#include "gamma_waves.h"
#include "sample.h"

namespace rirs
{
// The BvK reciprocal lattice enumerates every G + k - k' exactly once.
// Its volume provides the 1/Nk weight. A real potential uses one of each
// conjugate pair, including for a twisted mesh of the one-particle orbitals.
template<class Basis>
void build_potential(PotentialData& field, const RangeSplit& split, const Geometry& g,
                     const ModuleBase::Matrix3& repeat, const ModuleBase::Matrix3& reference,
                     const Points& centers, const Basis& basis, GammaRadials& radial, bool strain)
{
    if (!split.gamma) return;
    const ModuleBase::Matrix3 lattice=repeat*g.lattice;
    const double volume=std::abs(lattice.Det());
    ReciprocalSphere sphere;
    sphere.reference=repeat*reference;
    const char* request=std::getenv("RIRS_SPLIT_GMAX");
    size_t end=0;
    sphere.radius=request ? std::stod(request,&end) : 10*split.gamma;
    if (!(sphere.radius>0.) || !std::isfinite(sphere.radius) || (request && end!=std::string(request).size()))
        throw std::invalid_argument("invalid RIRS_SPLIT_GMAX");
    const Point origin;
    const GammaWaves waves=sphere.enumerate(lattice,origin,true);
    double maximum=0.;
    for (const Point& q:waves.vectors)
    {
        const double length=q.norm();
        maximum=std::max(maximum,length);
    }
    radial.build(basis,maximum);
    const GammaProjector pack(waves,radial,volume,split,strain,true,basis);
    field.stride=pack.stride();
    field.channels=dimension(pack.harmonics.size());
    const size_t count=waves.indices.size();
    const size_t length=checked_product(count,field.stride);
    field.waves.resize(length);
    field.residues.resize(3*count);
    #pragma omp parallel for
    for (size_t k=0;k<count;++k)
    {
        const double q2=waves.vectors[k].norm2();
        const CoulombWave v=split.complement(q2);
        const double weight=(k ? 2. : 1.)/volume;
        const double scale=weight*v.value;
        const double slope=2*weight*v.slope;
        double* packet=field.waves.data()+k*field.stride;
        pack.amplitudes(packet,k,scale,slope);
        for (int i=0;i<3;++i) field.residues[3*k+i]=waves.indices[k][i];
    }
    if (strain)
    {
        Row bare(field.stride);
        pack.amplitudes(bare.data(),0,1.,0.);
        for (int i=0;i<9;++i)
            for (int h=0;h<field.channels;++h)
                field.correction.push_back(bare[3+h]*split.zero.strain[i]/volume);
    }
    for (size_t a=0;a<centers.size();++a)
    {
        const Point& center=centers[a];
        for (int j=0;j<g.naux(a);++j)
        {
            const int h=pack.initial[g.type[a]]+j;
            field.columns.insert(field.columns.end(),{center.x,center.y,center.z,
                M_PI*pack.harmonics[h].l/2,double(h),double(a)});
        }
    }
    const double radius=*std::max_element(g.aux_radius.begin(),g.aux_radius.end());
    std::printf("RIRS_SPLIT,gamma=%.15g,support=%.12g,Gmax=%.12g,waves=%zu,V0=%.15g,volume=%.15g\n",
                split.gamma,radius,sphere.radius,count,split.zero.value,volume);
}
}
#endif
