#include "source_lcao/module_rt/fixed_occupied_set.h"

#include "source_base/parallel_blkcyc.h"
#include <gtest/gtest.h>
#include <limits>
#include <sstream>

TEST(FixedOccupiedSet, FreezesRaggedSupportAfterKWeightScaling)
{
    ModuleBase::matrix wg(3, 4);
    wg(0, 0) = 0.5;
    // At k = 0 the cutoff in wg is 0.5e-12. Keep only weights strictly above it.
    wg(0, 1) = 0.5e-12;
    wg(0, 2) = 0.75e-12;
    wg(0, 3) = 0.25e-12;
    wg(1, 0) = 1.5;
    wg(1, 2) = 0.75e-12;
    const std::vector<double> wk{0.5, 1.5, 0.0};
    Parallel_Blkcyclic layout;
    layout.set_serial(wg.nc, wg.nc);
    module_rt::FixedOccupiedSet set;
    EXPECT_EQ(set.at(0), nullptr);
    std::ostringstream log;
    set.prepare(wg, wk, 1e-12, layout, log);
    const std::vector<int> indices{0, 2};
    EXPECT_EQ(set.at(0)->indices, indices);
    EXPECT_EQ(set.at(1)->indices, std::vector<int>{0});
    EXPECT_TRUE(set.at(2)->indices.empty());
    EXPECT_DOUBLE_EQ(wg(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(wg(0, 3), 0.0);
    EXPECT_DOUBLE_EQ(wg(1, 2), 0.0);
    EXPECT_DOUBLE_EQ(set.at(0)->weights[1], 0.75e-12);
    EXPECT_DOUBLE_EQ(wg(0, 0), 0.5);
    EXPECT_NO_THROW(set.prepare(wg, wk, 1e-12, layout, log));
    wg(0, 0) = 0.4;
    EXPECT_THROW(set.prepare(wg, wk, 1e-12, layout, log), std::logic_error);
}

TEST(FixedOccupiedSet, StrictCutoffAndInvalidWeights)
{
    ModuleBase::matrix wg(1, 2);
    wg(0, 0) = 0.5e-12;
    std::ostringstream log;
    Parallel_Blkcyclic layout;
    layout.set_serial(wg.nc, wg.nc);
    module_rt::FixedOccupiedSet set;
    const std::vector<double> wk{1.0};
    wg(0, 1) = -0.1;
    EXPECT_THROW(set.prepare(wg, wk, 1e-12, layout, log), std::invalid_argument);
    EXPECT_DOUBLE_EQ(wg(0, 0), 0.5e-12);
    wg(0, 1) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(set.prepare(wg, wk, 1e-12, layout, log), std::invalid_argument);
    wg(0, 1) = 0.0;
    EXPECT_THROW(set.prepare(wg, wk, 1e-12, layout, log), std::invalid_argument);
    set.prepare(wg, wk, 0.0, layout, log);
    EXPECT_EQ(set.at(0)->indices, std::vector<int>{0});
    EXPECT_DOUBLE_EQ(set.at(0)->weights.front(), 0.5e-12);
}
