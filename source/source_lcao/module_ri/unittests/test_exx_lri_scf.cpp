#include "../exx_lri_scf.h"

#include <gtest/gtest.h>

using ExxLriScf::finish_step;
using ExxLriScf::outer_step;
using ExxLriScf::Step;

TEST(ExxLriScf, SemilocalPreconvergenceDoesNotCountAsExchange)
{
    EXPECT_EQ(Step::Repeat, outer_step(0, false, 1, 1, 0.0, 1e-6));
    EXPECT_EQ(Step::Repeat, outer_step(1, false, 2, 3, 1.0, 1e-6));
}

TEST(ExxLriScf, InitialDmCountsWithoutAPreviousEnergy)
{
    EXPECT_EQ(Step::Limit, outer_step(0, true, 1, 2, 0.0, 1e-6));
    EXPECT_EQ(Step::Converged, outer_step(0, true, 1, 1, 0.0, -1.0));
    EXPECT_EQ(Step::Repeat, outer_step(0, true, 2, 2, 0.0, 1e-6));
    EXPECT_EQ(Step::Limit, outer_step(1, true, 2, 2, 1e-6, 1e-6));
    EXPECT_EQ(Step::Converged, outer_step(1, true, 2, 2, 1e-7, 1e-6));
}

TEST(ExxLriScf, LimitDoesNotSatisfyEitherCriterion)
{
    EXPECT_EQ(Step::Limit, outer_step(2, false, 2, 12, 14.36, -1.0));
    EXPECT_EQ(Step::Limit, outer_step(35, false, 35, 5, 1e-8, -1.0));
    EXPECT_EQ(Step::Limit, outer_step(2, false, 2, 2, 1e-6, 1e-6));
}

TEST(ExxLriScf, ConvergenceTakesPrecedenceOnLastUpdate)
{
    EXPECT_EQ(Step::Converged, outer_step(2, false, 2, 1, 1.0, -1.0));
    EXPECT_EQ(Step::Converged, outer_step(2, false, 2, 4, 1e-7, 1e-6));
}

TEST(ExxLriScf, ExhaustionStopsBeforeAnotherInnerIteration)
{
    const int scf_nmax = 100;
    int iter = 8;
    EXPECT_FALSE(finish_step(Step::Limit, scf_nmax, iter));
    EXPECT_EQ(scf_nmax, iter);
    EXPECT_FALSE(finish_step(Step::Limit, scf_nmax, iter));
    EXPECT_EQ(scf_nmax, iter);
}

TEST(ExxLriScf, OnlyRepeatRestartsTheCounter)
{
    const int scf_nmax = 4;
    int iter = scf_nmax;
    EXPECT_FALSE(finish_step(Step::Repeat, scf_nmax, iter));
    EXPECT_EQ(0, iter);
    ++iter;
    EXPECT_TRUE(finish_step(Step::Converged, scf_nmax, iter));
    EXPECT_EQ(1, iter);
}
