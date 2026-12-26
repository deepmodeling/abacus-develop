#include "../ri_rs/virtual_spectrum.h"
#include "source_psi/psi.h"
#include <gtest/gtest.h>
#include <limits>

namespace
{
using namespace rirs::bands;

TEST(VirtualSpectrum, OnlyAugmentedFitsRequireSingleRank)
{
    EXPECT_NO_THROW(check_virtual_fit(4, false, false));
    EXPECT_NO_THROW(check_virtual_fit(1, true, false));
    EXPECT_NO_THROW(check_virtual_fit(1, true, true));
    EXPECT_THROW(check_virtual_fit(1, false, true), std::invalid_argument);
    EXPECT_THROW(check_virtual_fit(2, true, false), std::invalid_argument);
    EXPECT_THROW(check_virtual_fit(2, true, true), std::invalid_argument);
    EXPECT_THROW(check_virtual_fit(2, false, true), std::invalid_argument);
}

TEST(VirtualSpectrum, GammaFullWavefunctionStorage)
{
    const psi::Psi<double> wf(1, 304, 304, 304, true);
    const ModuleBase::matrix ekb(1, 84);
    ModuleBase::matrix wg(1, 84);
    std::fill_n(wg.c, 72, 2.);
    const int nk = wf.get_nk();
    const int columns = wf.get_nbands();
    const int nb = physical_bands(ekb, wg, nk, columns);
    ASSERT_EQ(84, nb);
    const Levels weights(wg.c, wg.c + nb);
    EXPECT_EQ(72, occupied(weights, 2.));
}

TEST(VirtualSpectrum, CheckBandAndKPointExtents)
{
    const ModuleBase::matrix ekb(2, 8);
    const ModuleBase::matrix wg(2, 8);
    const ModuleBase::matrix short_weights(2, 7);
    const ModuleBase::matrix missing_k(1, 8);
    EXPECT_EQ(8, physical_bands(ekb, wg, 2, 8));
    EXPECT_THROW(physical_bands(ekb, short_weights, 2, 8), std::invalid_argument);
    EXPECT_THROW(physical_bands(ekb, wg, 2, 7), std::invalid_argument);
    EXPECT_THROW(physical_bands(ekb, missing_k, 2, 8), std::invalid_argument);
    EXPECT_THROW(physical_bands(missing_k, wg, 2, 8), std::invalid_argument);
}

TEST(VirtualSpectrum, ClosedShell)
{
    const Levels weights = {.25, .25, 0., 0.};
    EXPECT_EQ(2, occupied(weights, .25));
    const Levels fractional = {.25, .1, 0.};
    const Levels hole = {.25, 0., .25};
    EXPECT_THROW(occupied(fractional, .25), std::invalid_argument);
    EXPECT_THROW(occupied(hole, .25), std::invalid_argument);
}

TEST(VirtualSpectrum, SmearingIsRelativeToTheSpinAndMeshWeight)
{
    const Levels up = {.25, .2499999, 1.e-7};
    const Levels down = {.25, 1.e-8, 0.};
    EXPECT_EQ(2, occupied(up, .25));
    EXPECT_EQ(1, occupied(down, .25));
    const Levels partial = {.25, 3.e-7, 0.};
    const Levels invalid = {.25, std::numeric_limits<double>::quiet_NaN()};
    EXPECT_THROW(occupied(partial, .25), std::invalid_argument);
    EXPECT_THROW(occupied(invalid, .25), std::invalid_argument);
}

TEST(VirtualSpectrum, CompleteSplitCluster)
{
    const Levels e = {.5, .5004, .7};
    EXPECT_EQ(2, window(e, 1));
    EXPECT_EQ(3, window(e, 4));
}

TEST(VirtualSpectrum, ComplexExchangeAndSubtraction)
{
    const Scalar i(0., 1.);
    const Block g = {1., i};
    const Block k = exchange(g, 1, 2, 1, .5);
    EXPECT_EQ(i, k[2]);
    EXPECT_EQ(-i, k[1]);
    const Levels e = {3., 3.};
    const Levels unchanged = spectrum(e, k, k, 2, .25);
    EXPECT_EQ(e, unchanged);
    const Block old = {-1., 0., 0., -1.};
    const Levels mixed = spectrum(e, old, k, 2, .25);
    EXPECT_NEAR(2.75, mixed[0], 1.e-14);
    EXPECT_NEAR(3.25, mixed[1], 1.e-14);
    EXPECT_EQ(3., e[0]);
}
}
