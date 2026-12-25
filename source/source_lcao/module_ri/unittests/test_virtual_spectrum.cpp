#include "../streaming/virtual_spectrum.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs::bands;

TEST(VirtualSpectrum, ClosedShell)
{
    const Levels weights = {.25, .25, 0., 0.};
    EXPECT_EQ(2, occupied(weights, .25));
    const Levels fractional = {.25, .1, 0.};
    const Levels hole = {.25, 0., .25};
    EXPECT_THROW(occupied(fractional, .25), std::invalid_argument);
    EXPECT_THROW(occupied(hole, .25), std::invalid_argument);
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
