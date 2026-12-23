#include "source_lcao/module_ri/streaming/grid_plan.h"
#include <gtest/gtest.h>

TEST(GridPlan, PruningIsOptIn)
{
    const rirs::GridPlan defaults(nullptr);
    EXPECT_FALSE(defaults.pruned);
    EXPECT_EQ(defaults.nr, 256);
    EXPECT_EQ(defaults.na, 3470);
    const rirs::GridPlan uniform("60x974:0:1e-12");
    EXPECT_FALSE(uniform.pruned);
    EXPECT_DOUBLE_EQ(uniform.cut, 1.e-12);
    const rirs::GridPlan pruned("60x1202:1:1e-12:pruned");
    EXPECT_TRUE(pruned.pruned);
    EXPECT_EQ(pruned.map, 1);
    EXPECT_EQ(pruned.na, 1202);
    EXPECT_DOUBLE_EQ(pruned.cut, uniform.cut);
    EXPECT_TRUE(rirs::GridPlan("60x974:pruned").pruned);
    EXPECT_THROW(rirs::GridPlan("60x302:pruned"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:0:0:other"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:2"), std::invalid_argument);
}
