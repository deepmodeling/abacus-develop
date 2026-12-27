#include "../exx_lri_scf.h"

#include <gtest/gtest.h>

using ExxLriScf::outer_loop_finished;

TEST(ExxLriScf, PreliminaryDensityNeedsAnExchangeUpdate)
{
    EXPECT_FALSE(outer_loop_finished(0, 1, 1, 0.0, 1e-6));
    EXPECT_FALSE(outer_loop_finished(1, 2, 3, 1.0, 1e-6));
}

TEST(ExxLriScf, SingleInnerIterationEndsTheOuterLoop)
{
    EXPECT_TRUE(outer_loop_finished(1, 3, 1, 1.0, -1.0));
    EXPECT_FALSE(outer_loop_finished(1, 3, 2, 0.0, -1.0));
}

TEST(ExxLriScf, EnergyThresholdIsStrict)
{
    EXPECT_TRUE(outer_loop_finished(1, 3, 2, 1e-7, 1e-6));
    EXPECT_FALSE(outer_loop_finished(1, 3, 2, 1e-6, 1e-6));
}

TEST(ExxLriScf, StepLimitUsesEquality)
{
    EXPECT_TRUE(outer_loop_finished(0, 0, 2, 1.0, -1.0));
    EXPECT_TRUE(outer_loop_finished(2, 2, 8, 1.0, -1.0));
    EXPECT_FALSE(outer_loop_finished(3, 2, 8, 1.0, -1.0));
}
