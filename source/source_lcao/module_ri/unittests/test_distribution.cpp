#include "../ri_rs/distribution.h"
#include <algorithm>
#include <climits>
#include <limits>
#include <stdexcept>
#include <vector>
#include <gtest/gtest.h>

using rirs::distributed::ProcessGrid;

TEST(Distribution, BudgetIncludesTailAndRejectsOverflow)
{
    EXPECT_EQ(rirs::sampling_capacity(130, 3, 2, 100), 63);
    EXPECT_EQ(rirs::sampling_capacity(133, 3, 2, 100), 64);
    EXPECT_EQ(rirs::sampling_capacity(133, 3, 2, 17), 17);
    EXPECT_EQ(rirs::sampling_capacity(5, 3, 2, 17), 1);
    EXPECT_THROW(rirs::sampling_capacity(4, 3, 2, 17), std::bad_alloc);
    EXPECT_THROW(rirs::sampling_capacity(2, 3, 2, 17), std::bad_alloc);
    EXPECT_THROW(rirs::sampling_capacity(4, 3, 1, 0), std::invalid_argument);
    EXPECT_THROW(rirs::sampling_sum({std::numeric_limits<size_t>::max(), 1}), std::overflow_error);
}

TEST(ProcessGrid, UniqueOwnersAndAlignedTail)
{
    for (int ranks : {1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 23, 35, 64})
    {
        for (int n : {1, 5, 67, 2059, 65537})
        {
            std::vector<int> visits(n);
            const int p = n + 17;
            size_t entries = 0;
            for (int rank = 0; rank < ranks; ++rank)
            {
                const ProcessGrid grid(rank, ranks, n, p);
                ASSERT_EQ(grid.nr * grid.nc, ranks);
                EXPECT_LE(grid.nr, grid.nc);
                const std::vector<int> rows = grid.sampling_rows(n);
                for (int row : rows) ++visits.at(row);
                const int local = grid.prefix(n, grid.block, grid.ir, grid.nr);
                const int columns = grid.prefix(p, grid.block, grid.ic, grid.nc);
                entries += size_t(local) * columns;
                const int stripe = grid.stripe(p);
                int offset = 0;
                for (int start = 0; start < p; start += stripe)
                {
                    const int width = std::min(stripe, p - start);
                    const int panel = grid.prefix(width, grid.block, grid.ic, grid.nc);
                    if (panel)
                    {
                        const int local_last = offset + panel - 1;
                        const int last = grid.global(local_last, grid.ic, grid.nc);
                        ASSERT_LT(last, start + width);
                        ASSERT_EQ(last, start + grid.global(panel - 1, grid.ic, grid.nc));
                    }
                    offset += panel;
                }
                EXPECT_EQ(columns, offset);
            }
            EXPECT_EQ(entries, size_t(n) * p);
            EXPECT_EQ(std::count(visits.begin(), visits.end(), 1), n);
        }
    }
}

TEST(ProcessGrid, LargestLocalCoordinate)
{
    const ProcessGrid grid(0, 1, INT_MAX, INT_MAX);
    EXPECT_EQ(grid.global(INT_MAX - 1, 0, 1), INT_MAX - 1);
    EXPECT_EQ(grid.prefix(INT_MAX, grid.block, 0, 1), INT_MAX);
    EXPECT_THROW(ProcessGrid(1, 1, 1, 1), std::invalid_argument);
}

TEST(ProcessGrid, RedistributionNeverOverflowsScalapack)
{
    for (int ranks : {1, 3, 6, 12, 16, 29})
    {
        for (int rows : {65537, 1100003, 50000003, INT_MAX})
        {
            const int cols = 4139;
            const ProcessGrid grid(0, ranks, rows, cols);
            for (int first = 0; first < cols;)
            {
                const int count = grid.transfer_width(rows, cols, first);
                ASSERT_GT(count, 0);
                ASSERT_LE(count, cols - first);
                ASSERT_LE(size_t(count) * rows, size_t(INT_MAX));
                if (first % grid.block) EXPECT_LE(count, grid.block - first % grid.block);
                first += count;
            }
        }
    }
}

TEST(MatrixExtent, LargeMatricesAndByteLimits)
{
    const std::size_t entries = rirs::checked_product(65537, 65537);
    EXPECT_EQ(entries, 4295098369ULL);
    EXPECT_EQ(rirs::checked_product(entries, sizeof(double)), 34360786952ULL);
    const std::size_t last = std::numeric_limits<std::size_t>::max() / sizeof(double);
    EXPECT_EQ(rirs::checked_product(last, sizeof(double)), last * sizeof(double));
    EXPECT_THROW(rirs::checked_product(last + 1, sizeof(double)), std::overflow_error);
    EXPECT_EQ(rirs::dimension(INT_MAX), INT_MAX);
    EXPECT_THROW(rirs::dimension(entries), std::overflow_error);
}

TEST(MatrixExtent, CollectiveKeepsComplexPairsTogether)
{
    for (int components : {1, 2})
    {
        const std::size_t limit = INT_MAX / components;
        for (std::size_t count : {std::size_t(0), limit - 1, limit, limit + 1, 5 * limit + 3})
        {
            std::size_t visited = 0;
            std::size_t chunks = 0;
            rirs::matrix_chunks(count, components, [&](std::size_t first, int length) {
                EXPECT_EQ(first, visited);
                EXPECT_GT(length, 0);
                EXPECT_LE(length, INT_MAX / components);
                visited += length;
                ++chunks;
            });
            EXPECT_EQ(visited, count);
            EXPECT_EQ(chunks, (count + limit - 1) / limit);
        }
    }
}

TEST(ProcessGrid, DiagonalRowsHaveExactlyOneOwner)
{
    const int n = 269;
    std::vector<int> visits(n);
    for (int rank = 0; rank < 6; ++rank)
    {
        const ProcessGrid grid(rank, 6, n, n);
        const int columns = grid.prefix(n, grid.block, grid.ic, grid.nc);
        for (int j = 0; j < columns; ++j)
        {
            const int index = grid.global(j, grid.ic, grid.nc);
            const int row = grid.local_row(index);
            if (row < 0) continue;
            EXPECT_EQ(grid.global(row, grid.ir, grid.nr), index);
            ++visits.at(index);
        }
    }
    EXPECT_EQ(std::count(visits.begin(), visits.end(), 1), n);
}
