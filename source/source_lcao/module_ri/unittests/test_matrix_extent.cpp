#include "source_lcao/module_ri/streaming/matrix_extent.h"
#include <gtest/gtest.h>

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
