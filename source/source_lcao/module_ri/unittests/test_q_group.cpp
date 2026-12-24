#include "source_lcao/module_ri/streaming/bloch.h"
#include "source_lcao/module_ri/streaming/q_group.h"
#include <gtest/gtest.h>

TEST(QGroup, PairedAndTwistedOwnership)
{
    const rirs::CellIndex period = {3, 3, 3};
    const rirs::Point origins[] = {rirs::Point(), rirs::Point(.1, 0., 0.)};
    for (const rirs::Point& origin : origins)
    {
        const rirs::Mesh mesh(period, origin);
        for (int groups : {1, 2, 4, 8, 16, 32})
        {
            std::vector<int> seen(mesh.count);
            int weight = 0;
            for (int group = 0; group < groups; ++group)
            {
                const std::vector<int> transfers = rirs::group_transfers(mesh, group, groups);
                for (int q : transfers)
                {
                    const int copies = mesh.multiplicity(q, mesh.real_boundary());
                    ++seen[q];
                    if (copies == 2) ++seen[mesh.opposite(q)];
                    weight += copies;
                }
            }
            for (int count : seen) EXPECT_EQ(count, 1);
            EXPECT_EQ(weight, mesh.count);
        }
    }
}

TEST(QGroup, BudgetAndOverride)
{
    const size_t cache = size_t(1) << 30;
    rirs::TransferMemory estimate = {15066, 2511, 15201, 8, 8, 1, 1, true, true, cache};
    const double free = 15. * cache;
    EXPECT_EQ(estimate.width(8, free, nullptr), 1);
    estimate.parts = 2;
    EXPECT_GT(estimate.width(8, free, "auto"), 1);
    EXPECT_EQ(estimate.width(8, free, "all"), 8);
    EXPECT_EQ(estimate.width(8, free, "4"), 4);
    EXPECT_EQ(estimate.width(8, 0., nullptr), 8);
    EXPECT_THROW(estimate.width(8, free, "3"), std::invalid_argument);
    EXPECT_THROW(estimate.width(8, free, "2.0"), std::invalid_argument);
    EXPECT_THROW(estimate.width(8, free, "0"), std::invalid_argument);
}
