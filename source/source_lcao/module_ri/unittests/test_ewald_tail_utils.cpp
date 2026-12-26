#include "source_lcao/module_ri/ewald_tail_utils.h"

#include "gtest/gtest.h"

#include <array>
#include <limits>
#include <string>

// Unit tests of the helpers of the real-space tail check of the Ewald sums
// in ewald_tail_utils.h. They do not depend on MPI.

TEST(EwaldTailUtils, ParseTailMode)
{
    EXPECT_EQ(EwaldVqDetail::parse_tail_mode("off"), EwaldVqDetail::TailMode::Off);
    EXPECT_EQ(EwaldVqDetail::parse_tail_mode("warn"), EwaldVqDetail::TailMode::Warn);
    EXPECT_EQ(EwaldVqDetail::parse_tail_mode("enlarge"), EwaldVqDetail::TailMode::Enlarge);
    EXPECT_EQ(EwaldVqDetail::parse_tail_mode("strict"), EwaldVqDetail::TailMode::Strict);
    EXPECT_THROW(EwaldVqDetail::parse_tail_mode("unknown"), std::invalid_argument);
}

TEST(EwaldTailUtils, PlanTailBlock)
{
    using EwaldVqDetail::TailBlockCoverage;
    const double bare_support = 4.0;
    const double gaussian_support = 6.0;

    // Both blocks exist inside both ranges: they are subtracted directly.
    const EwaldVqDetail::TailBlockPlan common = EwaldVqDetail::plan_tail_block(true, true, 3.0, bare_support, gaussian_support);
    EXPECT_EQ(common.coverage, TailBlockCoverage::Common);
    EXPECT_FALSE(common.use_bare_multipole);
    EXPECT_FALSE(common.use_gaussian_multipole);

    // Only the Gaussian block exists, and the bare block is beyond its range
    // inside the Gaussian range: the bare block is replaced by its limit.
    const EwaldVqDetail::TailBlockPlan bare_limit
        = EwaldVqDetail::plan_tail_block(false, true, 5.0, bare_support, gaussian_support);
    EXPECT_EQ(bare_limit.coverage, TailBlockCoverage::Common);
    EXPECT_TRUE(bare_limit.use_bare_multipole);
    EXPECT_FALSE(bare_limit.use_gaussian_multipole);

    // The block lies beyond both ranges: the two limits cancel exactly.
    const EwaldVqDetail::TailBlockPlan cancelled
        = EwaldVqDetail::plan_tail_block(false, false, 7.0, bare_support, gaussian_support);
    EXPECT_EQ(cancelled.coverage, TailBlockCoverage::AnalyticCancellation);

    // A block is missing inside its own range: the check cannot be completed.
    const EwaldVqDetail::TailBlockPlan incomplete
        = EwaldVqDetail::plan_tail_block(true, false, 5.0, bare_support, gaussian_support);
    EXPECT_EQ(incomplete.coverage, TailBlockCoverage::Incomplete);
}

TEST(EwaldTailUtils, AccumulateTailSample)
{
    EwaldVqDetail::TailStats stats;
    EwaldVqDetail::TailSample first;
    first.key = EwaldVqDetail::TailKey{0, 1, {2, 0, 0}};
    first.difference_norm = 1.0;
    EwaldVqDetail::TailSample second;
    second.key = EwaldVqDetail::TailKey{1, 0, {0, 2, 0}};
    second.difference_norm = 3.0;
    EwaldVqDetail::accumulate_tail_sample(stats, first);
    EwaldVqDetail::accumulate_tail_sample(stats, second);
    EXPECT_EQ(stats.shell_blocks, 2);
    EXPECT_DOUBLE_EQ(stats.sum_norm, 4.0);
    EXPECT_DOUBLE_EQ(stats.max_norm, 3.0);
    EXPECT_EQ(stats.worst_key, second.key);
}

TEST(EwaldTailUtils, DecideTail)
{
    using EwaldVqDetail::TailDecision;
    using EwaldVqDetail::TailMode;
    const EwaldVqDetail::TailTolerances tolerances{1e-12, 1e-10, 1e-8};
    EwaldVqDetail::TailStats stats;
    stats.reference_norm = 1.0;
    stats.coverage_complete = true;

    // A small tail is accepted in every mode.
    stats.max_norm = 1e-13;
    stats.sum_norm = 1e-12;
    EXPECT_EQ(EwaldVqDetail::decide_tail(stats, tolerances, TailMode::Enlarge, 0, 3), TailDecision::Accept);

    // A large tail is only reported in the warn mode ...
    stats.max_norm = 1e-6;
    stats.sum_norm = 1e-4;
    EXPECT_EQ(EwaldVqDetail::decide_tail(stats, tolerances, TailMode::Warn, 0, 3), TailDecision::Warn);

    // ... leads to an enlarged range in the adaptive modes ...
    EXPECT_EQ(EwaldVqDetail::decide_tail(stats, tolerances, TailMode::Strict, 0, 3), TailDecision::Expand);

    // ... and fails once the expansion limit is reached.
    EXPECT_EQ(EwaldVqDetail::decide_tail(stats, tolerances, TailMode::Enlarge, 3, 3), TailDecision::Fail);

    // The check is off: nothing is reported.
    EXPECT_EQ(EwaldVqDetail::decide_tail(stats, tolerances, TailMode::Off, 0, 3), TailDecision::Accept);
}

TEST(EwaldTailUtils, ExpandOddPeriod)
{
    const std::array<bool, 3> periodic{true, true, true};
    const EwaldVqDetail::TailCell period{3, 3, 3};
    const EwaldVqDetail::TailCell expanded = EwaldVqDetail::expand_odd_period(period, periodic, 1);
    EXPECT_EQ(expanded, (EwaldVqDetail::TailCell{5, 5, 5}));
    // A direction that is not periodic is not enlarged.
    const EwaldVqDetail::TailCell mixed = EwaldVqDetail::expand_odd_period(period, std::array<bool, 3>{true, true, false}, 1);
    EXPECT_EQ(mixed, (EwaldVqDetail::TailCell{5, 5, 3}));
    // An even period is not allowed.
    EXPECT_THROW(EwaldVqDetail::expand_odd_period(EwaldVqDetail::TailCell{4, 4, 4}, periodic, 1),
                 std::invalid_argument);
}

// The settings of the check are fixed in the code. By default the tail is
// reported and does not change the range, so that force and stress
// calculations are possible.
TEST(EwaldTailUtils, DefaultSettingsReportTheTail)
{
    const EwaldVqDetail::TailSettings& settings = EwaldVqDetail::tail_settings();
    const EwaldVqDetail::TailMode mode = EwaldVqDetail::parse_tail_mode(settings.mode);
    EXPECT_EQ(mode, EwaldVqDetail::TailMode::Warn);
    EXPECT_FALSE(EwaldVqDetail::uses_adaptive_realspace_range(mode));
    EXPECT_DOUBLE_EQ(settings.tolerances.abs_tol, 1e-12);
    EXPECT_DOUBLE_EQ(settings.tolerances.rel_tol, 1e-10);
    EXPECT_DOUBLE_EQ(settings.tolerances.sum_rel_tol, 1e-8);
    EXPECT_GE(settings.guard_cells, 1);
    EXPECT_GE(settings.max_expansions, 1);
}
