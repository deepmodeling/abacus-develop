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
    EXPECT_EQ(sample_batch_count(4480, 5952, 36032, 12 * gib), 1);
    EXPECT_EQ(sample_batch_count(7040, 9300, 56300, 12 * gib), 1);
    EXPECT_EQ(sample_batch_count(7040, 9300, 56300, 6 * gib), 2);
    EXPECT_EQ(sample_batch_count(0, 9300, 56300, 0), 0);
    EXPECT_THROW(sample_batch_count(1, 1, 1, gib), std::bad_alloc);
    EXPECT_THROW(sample_batch_count(1, -1, 1, gib), std::invalid_argument);
}

TEST(OrbitalGrid, ColumnMajorBatchesPreserveRowIdsInBothDirections)
{
    for (const int local : {0, 1, 257, 513})
    {
        const int batches = std::min(4, local);
        std::vector<int> rows(local);
        std::iota(rows.rbegin(), rows.rend(), 17);
        for (const bool reverse : {false, true})
        {
            const int inputs = reverse ? 10 : 3;
            const int outputs = reverse ? 3 : 7;
            const size_t input_size = size_t(inputs) * local;
            const size_t output_size = size_t(outputs) * local;
            Row xd(input_size);
            Row integral(output_size);
            for (int j = 0; j < inputs; ++j)
            {
                for (int i = 0; i < local; ++i) xd[i + local * j] = rows[i] + j * 1000;
            }
            int count = 0;
            sample_in_batches(xd, rows, integral, batches,
                [&](const Row& x, const std::vector<int>& ids, Row& y) {
                    ++count;
                    const size_t length = ids.size();
                    for (int j = 0; j < inputs; ++j)
                    {
                        for (size_t i = 0; i < length; ++i)
                        {
                            EXPECT_EQ(x[i + j * length], ids[i] + 1000 * j);
                        }
                    }
                    for (int j = 0; j < outputs; ++j)
                    {
                        for (size_t i = 0; i < length; ++i)
                        {
                            y[i + j * length] += x[i + (inputs - 1) * length] + 10000 * j;
                        }
                    }
                });
            EXPECT_EQ(count, batches);
            for (int j = 0; j < outputs; ++j)
            {
                for (int i = 0; i < local; ++i)
                {
                    EXPECT_EQ(integral[i + j * local], rows[i] + 1000 * (inputs - 1) + 10000 * j);
                }
            }
        }
    }
}
} // namespace
