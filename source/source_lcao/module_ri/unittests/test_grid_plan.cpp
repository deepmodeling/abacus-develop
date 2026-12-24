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
    EXPECT_THROW(rirs::GridPlan("4294967356x974"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x4294968270:pruned"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:4294967296:0:tail"), std::invalid_argument);
}

TEST(GridPlan, IndependentRadialAndPartitionOptions)
{
    using rirs::GridPlan;
    using rirs::Partition;
    const GridPlan defaults(nullptr);
    EXPECT_EQ(defaults.map, GridPlan::cosine);
    EXPECT_EQ(defaults.partition, Partition::legacy);
    EXPECT_FALSE(defaults.anchored);
    EXPECT_FALSE(defaults.smooth_aux);
    EXPECT_FALSE(defaults.tail);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:becke2:equal:tail").tail, 4.4);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:tail=3.8").tail, 3.8);
    EXPECT_THROW(GridPlan("60x974:tail=0.4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail=3.8:tail"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail=3.8:smooth"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail:smooth"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:smooth:tail"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:scale=1"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:bands=1"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:scale=0"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:scale=1:scale=2"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:pruned:bands=nan"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:m4:scale=2x"), std::invalid_argument);
    EXPECT_TRUE(GridPlan("60x974:mk:becke2:smooth").smooth_aux);
    EXPECT_THROW(GridPlan("60x974:smooth:smooth"), std::invalid_argument);
    EXPECT_TRUE(GridPlan("60x974:anchored:becke2").anchored);
    EXPECT_DOUBLE_EQ(defaults.bragg_fraction, 1.);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:mk:becke2:equal").bragg_fraction, 0.);
    EXPECT_DOUBLE_EQ(GridPlan("60x1202:pruned:half:ssf").bragg_fraction, .5);
    EXPECT_THROW(GridPlan("60x974:equal"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:ssf:half:equal"), std::invalid_argument);
    const GridPlan radial("60x974:0:1e-12:m4");
    EXPECT_EQ(radial.map, GridPlan::m4);
    EXPECT_FALSE(radial.pruned);
    EXPECT_EQ(radial.partition, Partition::legacy);
    const GridPlan both("60x1202:0:1e-12:pruned:ssf:mk");
    EXPECT_EQ(both.map, GridPlan::mk);
    EXPECT_DOUBLE_EQ(both.cut, radial.cut);
    EXPECT_TRUE(both.pruned);
    EXPECT_EQ(both.partition, Partition::ssf);
    const GridPlan partition("60x974:becke3");
    EXPECT_EQ(partition.map, 0);
    EXPECT_EQ(partition.partition, Partition::becke3);
    EXPECT_EQ(GridPlan("60x974:1:becke2").partition, Partition::becke2);
    EXPECT_THROW(GridPlan("60x974:mk:m4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:1:0:m4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:ssf:becke3"), std::invalid_argument);
}
