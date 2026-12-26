#include "../ri_rs/coulomb_metric.h"
#include <gtest/gtest.h>
#include <set>

TEST(GammaProjector, UsesScreenedZeroModeForEachKernel)
{
    const std::vector<std::vector<std::vector<int>>> basis={{{0}}};
    rirs::GammaWaves waves;
    waves.vectors.emplace_back(0.,0.,0.);
    rirs::GammaRadials radial;
    radial.table={{1.,0.},{1.,0.}};
    const double volume=100.;
    const double screens[]={.11,.15,.20,.22};
    for (const double omega:screens)
    {
        const rirs::GammaProjector pack(waves,radial,volume,omega,true,true,basis);
        rirs::Row wave(pack.stride());
        pack(wave.data(),0);
        EXPECT_NEAR(wave[3],1./(2*omega*std::sqrt(volume)),1.e-13);
        EXPECT_EQ(wave[4],0.);
        EXPECT_EQ(wave[5],0.);
        EXPECT_EQ(wave[6],0.);
    }
}

TEST(GammaProjector, ScreenedAmplitudeAndDerivativeMatchFiniteWavevector)
{
    const std::vector<std::vector<std::vector<int>>> basis={{{0}}};
    const double q=.41610498723043621;
    const double h=1.e-6;
    const double volume=3442.951;
    rirs::GammaWaves waves;
    waves.vectors.emplace_back(0.,0.,q);
    rirs::GammaRadials radial;
    radial.table.assign(150,{1.,0.});
    for (const double omega : {.11,.20})
    {
        const rirs::GammaProjector pack(waves,radial,volume,omega,true,true,basis);
        rirs::Row wave(pack.stride());
        pack(wave.data(),0);
        const double range=1./(4*omega*omega);
        const double plus=q+h;
        const double minus=q-h;
        const double high=std::sqrt(2*(1-std::exp(-plus*plus*range))/volume)/plus;
        const double low=std::sqrt(2*(1-std::exp(-minus*minus*range))/volume)/minus;
        const double exact=std::sqrt(2*(1-std::exp(-q*q*range))/volume)/q;
        EXPECT_NEAR(wave[3],exact,1.e-14);
        EXPECT_NEAR(wave[6],(high-low)/(2*h),1.e-10);
    }
}

TEST(GammaProjector, HighAngularMomentumSatisfiesAdditionTheorem)
{
    const int l=12;
    std::vector<std::vector<std::vector<int>>> basis(1);
    basis[0].resize(l+1);
    basis[0][l].push_back(0);
    rirs::GammaWaves waves;
    waves.vectors.emplace_back(.01,.02,.02);
    rirs::GammaRadials radial;
    radial.table.assign(13,{1.,0.});
    const double omega=.11;
    const rirs::GammaProjector pack(waves,radial,1.,omega,true,false,basis);
    rirs::Row wave(pack.stride());
    pack(wave.data(),0);
    double sum=0.;
    for (int i=0;i<=2*l;++i) sum+=wave[3+i]*wave[3+i];
    const double q2=waves.vectors[0].norm2();
    const double expected=-(2*l+1)*std::expm1(-q2/(4*omega*omega))/q2;
    EXPECT_NEAR(sum,expected,1.e-9);
    for (const double v:wave) EXPECT_TRUE(std::isfinite(v));
}

namespace
{
using ModuleBase::Matrix3;
using namespace rirs;

TEST(RangeSplit, ScreenedFourierIntegral)
{
    RangeSplit split;
    split.omega = .11;
    for (double gamma : {.35,.45,.55})
    {
        split.gamma = gamma;
        for (double q : {0.,1.e-12,.03,.8,3.})
        {
            const double q2 = q*q;
            const CoulombWave sr = short_range(q2,gamma);
            const CoulombWave lr = split.complement(q2);
            // Independent sine transform of the real-space erfc kernel.
            double radial = 0.;
            const double h = .0005;
            for (int i=1; i<50000; ++i)
            {
                const double r = h*i;
                const double sinc = q ? std::sin(q*r)/q : r;
                radial += (i%2 ? 4 : 2)*sinc*std::erfc(gamma*r);
            }
            EXPECT_NEAR(sr.value,4*M_PI*h*radial/3,1.e-10);
            const double a = 0.25/(split.omega*split.omega);
            const double full = q ? -4*M_PI*std::expm1(-q2*a)/q2 : 4*M_PI*a;
            EXPECT_NEAR(lr.value,full-sr.value,1.e-12);
            EXPECT_NEAR(sr.slope+lr.slope,short_range(q2,split.omega).slope,1.e-10);
        }
    }
    split.gamma = split.omega;
    EXPECT_EQ(0.,split.complement(0.).value);
    EXPECT_EQ(0.,split.complement(1.).slope);
    split.gamma = std::nextafter(split.omega,1.);
    EXPECT_GT(split.complement(1.e-24).value,0.);
}

TEST(RangeSplit, MadelungAndFinitePart)
{
    RangeSplit split;
    const Matrix3 cubic(8,0,0,0,8,0,0,0,8);
    split.zero.evaluate(cubic);
    EXPECT_NEAR(split.zero.value/64,2.837297479480619,1.e-13);
    for (double gamma : {.35,.45,.55})
    {
        split.gamma = gamma;
        for (double q2 : {0.,.125,3.})
        {
            const double total = q2 ? 4*M_PI/q2 : split.zero.value;
            EXPECT_NEAR(split.complement(q2).value+short_range(q2,gamma).value,total,1.e-12);
        }
    }
}

TEST(RangeSplit, ShearAndDilation)
{
    const Matrix3 cell(5,.4,.1,1,7,-.3,.9,.1,8);
    const double h = 0.0004;
    for (double omega : {0.,.11})
    {
        RangeSplit split;
        split.gamma = .45;
        split.omega = omega;
        if (!omega) split.zero.evaluate(cell);
        for (const Point& q : {Point(),Point(.3,.5,-.7)})
        {
            const double q2 = q.norm2();
            const CoulombWave wave = split.complement(q2);
            for (int axis=0; axis<9; ++axis)
            {
                double energy[5]={};
                for (int step=-2; step<=2; ++step)
                {
                    double f[9]={1,0,0,0,1,0,0,0,1};
                    f[axis] += step*h;
                    const Matrix3 strain(f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8]);
                    const Matrix3 deformed = cell*strain.Transpose();
                    const Point vector = q*strain.Inverse();
                    RangeSplit displaced = split;
                    if (!omega) displaced.zero.evaluate(deformed);
                    const double square = vector.norm2();
                    energy[step+2] = displaced.complement(square).value/deformed.Det();
                }
                const double numerical = (energy[0]-energy[4]+8*(energy[3]-energy[1]))/(12*h);
                const double correction = q2 ? 0. : split.zero.strain[axis];
                const double volume = axis%4 ? 0. : wave.value;
                const double exact = (correction-2*wave.slope*q[axis/3]*q[axis%3]-volume)/cell.Det();
                EXPECT_NEAR(exact,numerical,1.e-10);
            }
        }
    }
}
}

TEST(ReciprocalSphere, TriclinicBoundsMatchAnOversizedIntegerBox)
{
    rirs::ReciprocalSphere sphere;
    sphere.reference=ModuleBase::Matrix3(4.,0.,0.,3.8,5.,0.,-1.1,0.2,12.);
    sphere.radius=4.1;
    const rirs::Point origin;
    const rirs::ReciprocalSphere::Waves half=sphere.enumerate(sphere.reference,origin,true);
    const rirs::ReciprocalSphere::Waves full=sphere.enumerate(sphere.reference,origin,false);
    const rirs::Point shift(.3,-.25,.5);
    const rirs::ReciprocalSphere::Waves shifted=sphere.enumerate(sphere.reference,shift,false);
    std::set<rirs::ReciprocalSphere::Index> expected;
    const ModuleBase::Matrix3 dual=2*M_PI*sphere.reference.Inverse().Transpose();
    size_t shifted_count=0;
    for (int i=-15;i<=15;++i)
        for (int j=-15;j<=15;++j)
            for (int k=-15;k<=15;++k)
            {
                const rirs::Point index(i,j,k);
                if (((index+shift)*dual).norm()<=sphere.radius) ++shifted_count;
                if (i<0 || (!i && (j<0 || (!j && k<0)))) continue;
                if ((index*dual).norm()<=sphere.radius) expected.insert({{i,j,k}});
            }
    const std::set<rirs::ReciprocalSphere::Index> actual(half.indices.begin(),half.indices.end());
    EXPECT_EQ(expected,actual);
    EXPECT_EQ(2*half.vectors.size()-1,full.vectors.size());
    EXPECT_EQ(shifted_count,shifted.vectors.size());
}

TEST(ReciprocalSphere, ShearKeepsBoundaryIndicesAndDifferentiatesTheDual)
{
    rirs::ReciprocalSphere sphere;
    sphere.reference=ModuleBase::Matrix3(6.,0.,0.,1.,5.,0.,0.,0.,7.);
    sphere.radius=2*M_PI;
    const double h=1.e-5;
    ModuleBase::Matrix3 plus=sphere.reference;
    ModuleBase::Matrix3 minus=sphere.reference;
    plus.e21+=h*plus.e22;
    minus.e21-=h*minus.e22;
    const rirs::Point origin;
    const rirs::ReciprocalSphere::Waves left=sphere.enumerate(minus,origin,true);
    const rirs::ReciprocalSphere::Waves right=sphere.enumerate(plus,origin,true);
    ASSERT_EQ(left.indices,right.indices);
    for (size_t i=0;i<left.vectors.size();++i)
    {
        const rirs::Point dq=(right.vectors[i]-left.vectors[i])/(2*h);
        EXPECT_NEAR(dq.x,0.,1.e-9);
        EXPECT_NEAR(dq.y,-left.vectors[i].x,1.e-9);
        EXPECT_NEAR(dq.z,0.,1.e-9);
    }
}

TEST(ReciprocalSphere, ResolvesNonmonotoneAuxiliaryTails)
{
    const rirs::Row psif={1.,2.,0.,1.e-3,0.,1.e-5};
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-6),1.);
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-9),3.);
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-12),5.);
    EXPECT_THROW(rirs::radial_cutoff(psif,1.,.11,0.),std::invalid_argument);
}

namespace
{
struct AuxiliaryTail
{
    rirs::Row samples;
    const rirs::Row& get_psif() const { return samples; }
    double getDk() const { return 1.; }
    double getKcut() const { return 6.; }
};
} // namespace

TEST(ReciprocalSphere, AppliesRequestedToleranceAcrossAuxiliaryChannels)
{
    const AuxiliaryTail tail{{1., 2., 0., 1.e-3, 0., 1.e-5}};
    std::vector<std::vector<std::vector<AuxiliaryTail>>> basis = {{{tail}}};
    EXPECT_DOUBLE_EQ(rirs::reciprocal_cutoff(basis, .11), 3.);
    EXPECT_DOUBLE_EQ(rirs::reciprocal_cutoff(basis, .11, 1.e-6), 1.);
    EXPECT_DOUBLE_EQ(rirs::reciprocal_cutoff(basis, .11, 1.e-12), 5.);
    basis.front().front().push_back(AuxiliaryTail{});
    EXPECT_DOUBLE_EQ(rirs::reciprocal_cutoff(basis, .11, 1.e-12), 6.);
    EXPECT_THROW(rirs::reciprocal_cutoff(basis, .11, 1.), std::invalid_argument);
}
