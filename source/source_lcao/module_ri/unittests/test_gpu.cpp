#include "../ri_rs/gpu.h"
#include "../ri_rs/distributed_matrix.h"
#include <gtest/gtest.h>

TEST(LocalSolver, SignedDensityHistoryPreservesOnlyPositiveOccupations)
{
    rirs::LocalSolver solver;
    rirs::GPU gpu;
    const rirs::Row physical{0.5, 0.5, 0.5, 0.5};
    rirs::Row d = physical;
    solver.project_density(2, d, gpu);
    EXPECT_EQ(physical, d);

    // 1.1 |+><+| - 0.1 |-><-| has positive diagonal but its Hadamard
    // square is indefinite, even after the 1e-8 diagonal regularizer.
    d = {0.5, 0.6, 0.6, 0.5};
    solver.project_density(2, d, gpu);
    for (double element : d) EXPECT_NEAR(0.55, element, 1.e-14);
}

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
