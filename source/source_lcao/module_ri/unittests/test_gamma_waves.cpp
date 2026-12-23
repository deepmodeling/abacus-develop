#include "source_lcao/module_ri/streaming/gamma_waves.h"
#include <gtest/gtest.h>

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
