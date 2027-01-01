#include "source_base/module_math/math_sort.h"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <utility>
#include <vector>

TEST(MathSortTest, Heapsort)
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

TEST(MathSortTest, HeapsortPreservesCallerIndicesAndHandlesDuplicates)
{
    const std::vector<double> orig_rr = {3.0, 1.0, 3.0, 2.0, 1.0, 3.0};
    const std::vector<int> orig_id = {40, 20, 10, 50, 30, 5};
    std::vector<double> rr = orig_rr;
    std::vector<int> id = orig_id;

    const int number = static_cast<int>(rr.size());
    ModuleBase::heapsort(number, rr.data(), id.data());

    const std::vector<double> expected_rr = {1.0, 1.0, 2.0, 3.0, 3.0, 3.0};
    EXPECT_EQ(rr, expected_rr);

    // Verify each (rr[k], id[k]) pair matches an original (orig_rr[j], orig_id[j]) pair.
    const std::size_t pair_count = orig_rr.size();
    std::vector<std::pair<double, int>> actual_pairs(pair_count);
    std::vector<std::pair<double, int>> expected_pairs(pair_count);
    for (std::size_t k = 0; k < pair_count; ++k)
    {
        actual_pairs[k] = std::make_pair(rr[k], id[k]);
        expected_pairs[k] = std::make_pair(orig_rr[k], orig_id[k]);
    }
    std::sort(actual_pairs.begin(), actual_pairs.end());
    std::sort(expected_pairs.begin(), expected_pairs.end());
    EXPECT_EQ(actual_pairs, expected_pairs);
}

TEST(MathSortTest, HeapsortEdgeCases)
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

TEST(MathSortTest, HpsortAutoInitIndices)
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

TEST(MathSortTest, HpsortPreservesCallerIndicesAndBreaksTiesByIndex)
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

TEST(MathSortTest, HpsortEdgeCases)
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
