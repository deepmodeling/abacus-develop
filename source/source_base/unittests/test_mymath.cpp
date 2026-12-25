#include "../mymath.h"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

TEST(MymathTest, Heapsort)
{
    const int number = 5;
    const std::size_t count = static_cast<std::size_t>(number);
    std::vector<double> rr = {10.0, 9.0, 8.0, 7.0, 6.0};
    std::vector<int> index(count, 0);

    ModuleBase::heapsort(number, rr.data(), index.data());

    for (std::size_t i = 0; i + 1 < rr.size(); ++i)
    {
        EXPECT_LT(rr[i], rr[i + 1]);
    }
    EXPECT_EQ(index[0], 4);
    EXPECT_EQ(index[4], 0);
}

TEST(MymathTest, HeapsortPreservesCallerIndicesAndHandlesDuplicates)
{
    const std::vector<double> orig_rr = {3.0, 1.0, 3.0, 2.0, 1.0, 3.0};
    const std::vector<int> orig_id = {40, 20, 10, 50, 30, 5};
    std::vector<double> rr = orig_rr;
    std::vector<int> id = orig_id;

    const int number = static_cast<int>(rr.size());
    ModuleBase::heapsort(number, rr.data(), id.data());

    const std::vector<double> expected_rr = {1.0, 1.0, 2.0, 3.0, 3.0, 3.0};
    EXPECT_EQ(rr, expected_rr);

    // Every output entry (rr[k], id[k]) must match its original input pair.
    std::vector<int> sorted_ids = id;
    std::sort(sorted_ids.begin(), sorted_ids.end());
    const std::vector<int> expected_sorted_ids = {5, 10, 20, 30, 40, 50};
    EXPECT_EQ(sorted_ids, expected_sorted_ids);
}

TEST(MymathTest, HeapsortEdgeCases)
{
    ModuleBase::heapsort(0, nullptr, nullptr);
    ModuleBase::heapsort(-2, nullptr, nullptr);

    std::vector<double> single_rr = {42.0};
    std::vector<int> single_index = {0};
    ModuleBase::heapsort(1, single_rr.data(), single_index.data());
    EXPECT_DOUBLE_EQ(single_rr[0], 42.0);
    EXPECT_EQ(single_index[0], 0);

    std::vector<double> empty_rr = {7.0};
    std::vector<int> empty_index = {9};
    ModuleBase::heapsort(0, empty_rr.data(), empty_index.data());
    EXPECT_DOUBLE_EQ(empty_rr[0], 7.0);
    EXPECT_EQ(empty_index[0], 9);
}

TEST(MymathTest, HpsortAutoInitIndices)
{
    const int number = 5;
    const std::size_t count = static_cast<std::size_t>(number);
    std::vector<double> rr = {10.0, 9.0, 8.0, 7.0, 6.0};
    std::vector<int> index(count, 0);

    ModuleBase::hpsort(number, rr.data(), index.data());

    const std::vector<double> expected_rr = {6.0, 7.0, 8.0, 9.0, 10.0};
    const std::vector<int> expected_index = {5, 4, 3, 2, 1};
    EXPECT_EQ(rr, expected_rr);
    EXPECT_EQ(index, expected_index);
}

TEST(MymathTest, HpsortPreservesCallerIndicesAndBreaksTiesByIndex)
{
    const int number = 6;
    std::vector<double> rr = {3.0, 1.0, 3.0, 2.0, 1.0, 3.0};
    std::vector<int> index = {40, 20, 10, 50, 30, 5};

    ModuleBase::hpsort(number, rr.data(), index.data());

    const std::vector<double> expected_rr = {1.0, 1.0, 2.0, 3.0, 3.0, 3.0};
    const std::vector<int> expected_index = {20, 30, 50, 5, 10, 40};
    EXPECT_EQ(rr, expected_rr);
    EXPECT_EQ(index, expected_index);
}

TEST(MymathTest, HpsortEdgeCases)
{
    std::vector<double> single_rr = {42.0};
    std::vector<int> single_index = {0};
    ModuleBase::hpsort(1, single_rr.data(), single_index.data());
    EXPECT_DOUBLE_EQ(single_rr[0], 42.0);
    EXPECT_EQ(single_index[0], 1);

    std::vector<double> empty_rr = {7.0};
    std::vector<int> empty_index = {9};
    ModuleBase::hpsort(0, empty_rr.data(), empty_index.data());
    EXPECT_DOUBLE_EQ(empty_rr[0], 7.0);
    EXPECT_EQ(empty_index[0], 9);
}
