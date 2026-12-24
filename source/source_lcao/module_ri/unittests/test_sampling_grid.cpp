#include "source_lcao/module_ri/streaming/sampling_grid.h"
#include <gtest/gtest.h>

TEST(SamplingGrid, EmptyAndOversizedLaunchesAreRejected)
{
    EXPECT_THROW(sampling_grid(1, 0), std::invalid_argument);
    EXPECT_THROW(sampling_grid(1, -1), std::invalid_argument);
    EXPECT_THROW(sampling_grid(0, 1), std::invalid_argument);
    const size_t invalid = size_t(INT_MAX) + 1;
    EXPECT_THROW(sampling_grid(invalid, 1), std::invalid_argument);
    EXPECT_NO_THROW(sampling_clear(nullptr, 0));
}

TEST(SamplingGrid, LastSliceCoversAllColumns)
{
    for (const int count : {1, 65535, 65536, INT_MAX})
    {
        const dim3 grid = sampling_grid(7, count);
        EXPECT_EQ(grid.x, 7u);
        EXPECT_LE(grid.y, 65535u);
        EXPECT_LE(grid.z, 65535u);
        EXPECT_GE(size_t(grid.y) * grid.z, size_t(count));
        EXPECT_LT(size_t(grid.y) * (grid.z - 1), size_t(count));
    }
}
