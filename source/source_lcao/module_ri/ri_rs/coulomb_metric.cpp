#include "coulomb_metric.h"

namespace rirs
{
// k^2 from the spherical measure cancels the Coulomb denominator.
// The normalization of the radial Fourier transform cancels in the ratio.
double radial_cutoff(const Row& psif, double dk, double omega, double tolerance)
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

ReciprocalSphere::Waves ReciprocalSphere::enumerate(const ModuleBase::Matrix3& lattice,
                                                   const Point& shift, bool half) const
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
                waves.indices.push_back({{i,j,k}});
                waves.vectors.push_back(wavevector);
            }
    return waves;
}

// Fourier coefficient (including 4 pi) and derivative w.r.t. |q|^2.
// For HSE the complement integrates exp(-t |q|^2) from 1/(4 gamma^2)
// to 1/(4 omega^2). Factor out the slower exponential before subtracting.
CoulombWave gaussian_interval(double q2, double start, double width)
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

CoulombWave short_range(double q2, double gamma)
{
    const double width = 0.25/(gamma*gamma);
    return gaussian_interval(q2,0.,width);
}

// Massidda's lambda -> 0 integral minus the nonzero reciprocal sum,
// evaluated by Poisson summation on the Born-von Karman cell. The
// Ewald parameter is arbitrary and held fixed when differentiating.
void CoulombZero::evaluate(const ModuleBase::Matrix3& lattice)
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

CoulombWave RangeSplit::complement(double q2) const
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

RangeSplit GammaProjector::screened_metric(double omega)
{
    if (!(omega>0.)) throw std::invalid_argument("expected positive screened exchange omega");
    RangeSplit kernel;
    kernel.omega=omega;
    return kernel;
}

// A sine column for the complementary field shifts the orbital phase by pi/2.
void GammaProjector::describe(Row& columns, const Point& center, int atom, int type, int orbital, int part) const
{
    const int channel = initial[type] + orbital;
    const double angle = M_PI * (harmonics[channel].l + part) / 2;
    const double index = channel;
    const double owner = atom;
    columns.insert(columns.end(), {center.x, center.y, center.z, angle, index, owner});
}

// Pack G, screened amplitudes and optionally the three Cartesian
// derivatives. G.R stays invariant at fixed fractional coordinates.
void GammaProjector::operator()(double* out, size_t k) const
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

void GammaProjector::amplitudes(double* out, size_t k, double scale, double slope) const
{
    const Point& q = waves.vectors[k];
    const double norm = q.norm();
    const Point unit = norm ? q*(1./norm) : Point(0,0,1);
    const int channels=(lmax+1)*(lmax+1);
    thread_local Row scratch;
    const size_t entries = size_t(4) * channels;
    scratch.resize(entries);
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
} // namespace rirs
