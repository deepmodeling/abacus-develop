#include "source_lcao/module_ri/streaming/process_grid.h"
#include <gtest/gtest.h>

using rirs::distributed::ProcessGrid;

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
                        const int last = grid.global(offset + panel - 1, grid.ic, grid.nc);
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
