#ifndef ABACUS_RIRS_RECIPROCAL_H
#define ABACUS_RIRS_RECIPROCAL_H

#include "grid.h"
#include "source_base/matrix3.h"
#include <cstdlib>
#include <string>

namespace rirs
{
// k^2 from the spherical measure cancels the Coulomb denominator.
// The normalization of the radial Fourier transform cancels in the ratio.
inline double radial_cutoff(const Row& psif, double dk, double omega, double tolerance)
{
    if (psif.size()<2 || !(dk>0 && omega>=0 && tolerance>0 && tolerance<1))
        throw std::invalid_argument("invalid RI-RS radial Fourier mesh or tail tolerance");
    Row weight(psif.size());
    double norm=0.;
    for (size_t j=1; j<psif.size(); ++j)
    {
        const double k=j*dk;
        const double screening=omega ? -std::expm1(-k*k/(4*omega*omega)) : 1.;
        weight[j]=screening*psif[j]*psif[j];
        norm+=weight[j];
    }
    if (!(norm>0) || !std::isfinite(norm))
        throw std::invalid_argument("invalid RI-RS auxiliary Coulomb norm");
    double tail=0.;
    size_t j=psif.size()-1;
    while (j>1 && tail+weight[j]<=tolerance*norm)
    {
        tail+=weight[j];
        --j;
    }
    return j*dk;
}

template<class Aux>
double reciprocal_cutoff(const Aux& basis, double omega)
{
    // Relative discarded screened Coulomb norm per radial function.
    const char* request=std::getenv("RIRS_G_TOL");
    const double tolerance=request ? std::stod(request) : 1.e-10;
    double radius=0.;
    for (const typename Aux::value_type& species:basis)
        for (const typename Aux::value_type::value_type& channel:species)
            for (const typename Aux::value_type::value_type::value_type& f:channel)
            {
                const Row& psif=f.get_psif();
                const double dk=f.getDk();
                const double limit=psif.empty() ? f.getKcut() : radial_cutoff(psif,dk,omega,tolerance);
                radius=std::max(radius,limit);
            }
    if (!(radius>0.) || !std::isfinite(radius)) throw std::invalid_argument("invalid RI-RS Gmax");
    return radius;
}

// The centre and the deformed lattice both have Cartesian rows in bohr.
// The clipping test uses only the centre, including for a shifted G+q.
struct ReciprocalSphere
{
    ModuleBase::Matrix3 reference;
    double radius=0.;

    using Index=std::array<int,3>;
    struct Waves
    {
        std::vector<Index> indices;
        Points vectors;
    };
    Waves enumerate(const ModuleBase::Matrix3& lattice,const Point& shift,bool half) const
    {
        const ModuleBase::Matrix3 reference_dual=2*M_PI*reference.Inverse().Transpose();
        const ModuleBase::Matrix3 dual=2*M_PI*lattice.Inverse().Transpose();
        int limit[3];
        for (int axis=0;axis<3;++axis)
        {
            Point direction;
            direction[axis]=1.;
            const double length=(direction*reference).norm();
            const double bound=radius*length/(2*M_PI)+std::abs(shift[axis]);
            limit[axis]=std::ceil(bound);
        }
        Waves waves;
        const int first=half ? 0 : -limit[0];
        for (int i=first;i<=limit[0];++i)
            for (int j=-limit[1];j<=limit[1];++j)
                for (int k=-limit[2];k<=limit[2];++k)
                {
                    if (half && !i && (j<0 || (!j && k<0))) continue;
                    const Point index=Point(i,j,k)+shift;
                    if ((index*reference_dual).norm2()>radius*radius) continue;
                    const Point wavevector=index*dual;
                    if (half) waves.indices.push_back({{i,j,k}});
                    waves.vectors.push_back(wavevector);
                }
        return waves;
    }
};
} // namespace rirs
#endif
