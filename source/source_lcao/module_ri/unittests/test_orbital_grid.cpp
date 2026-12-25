#include "../ri_rs/orbital_grid.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <climits>
#include <cstddef>
#include <new>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace
{
using namespace rirs;

TEST(SamplingGrid, EmptyAndOversizedLaunchesAreRejected)
{
    EXPECT_THROW(SamplingShape(1, 0), std::invalid_argument);
    EXPECT_THROW(SamplingShape(1, -1), std::invalid_argument);
    EXPECT_THROW(SamplingShape(0, 1), std::invalid_argument);
    const size_t invalid = size_t(INT_MAX) + 1;
    EXPECT_THROW(SamplingShape(invalid, 1), std::invalid_argument);
#ifdef __CUDA
    EXPECT_NO_THROW(sampling_clear(nullptr, 0));
#endif
}

TEST(SamplingGrid, LastSliceCoversAllColumns)
{
    for (const int count : {1, 65535, 65536, INT_MAX})
    {
        const SamplingShape grid(7, count);
        EXPECT_EQ(grid.x, 7u);
#ifdef __CUDA
        const dim3 launch = sampling_grid(7, count);
        EXPECT_EQ(launch.x, grid.x);
        EXPECT_EQ(launch.y, grid.y);
        EXPECT_EQ(launch.z, grid.z);
#endif
        EXPECT_LE(grid.y, 65535u);
        EXPECT_LE(grid.z, 65535u);
        EXPECT_GE(size_t(grid.y) * grid.z, size_t(count));
        EXPECT_LT(size_t(grid.y) * (grid.z - 1), size_t(count));
    }
}

TEST(OrbitalGrid, SampleCountHonorsDeviceBudget)
{
    const size_t gib = size_t(1) << 30;
    EXPECT_GE(sample_row_capacity(5952, 36032, 12 * gib), 4480u);
    EXPECT_GE(sample_row_capacity(9300, 56300, 12 * gib), 7040u);
    const size_t small = sample_row_capacity(9300, 56300, 6 * gib);
    EXPECT_GE(small, 3520u);
    EXPECT_LT(small, 7040u);
    EXPECT_EQ(sample_row_capacity(9300, 56300, gib), 0u);
    EXPECT_THROW(sample_row_capacity(-1, 1, gib), std::invalid_argument);
}
} // namespace
