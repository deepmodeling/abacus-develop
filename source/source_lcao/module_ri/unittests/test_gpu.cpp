#include "../ri_rs/gpu.h"
#include <gtest/gtest.h>

TEST(DeviceBuffer, ReusesCapacityAndMultipliesTransposedPanels)
{
    rirs::DeviceBuffer<int> columns;
    columns.reserve(9);
    int* original = columns.data;
    columns.load({1, 2});
    EXPECT_EQ(original, columns.data);
    EXPECT_EQ(9u, columns.capacity);

    rirs::GPU gpu;
    const rirs::Row a{1,2,3,4,5,6};
    EXPECT_EQ(rirs::Row({22,28}), gpu.multiply(2,1,3,a,{1,2,3}));
    EXPECT_EQ(rirs::Row({35,44,44,56}), gpu.multiply(2,2,3,a,a,true));
    EXPECT_EQ(rirs::Row({8,18,28}), gpu.multiply(3,1,2,a,{2,3},false,true));
    EXPECT_TRUE(gpu.multiply(0,2,3,{},a).empty());
}
