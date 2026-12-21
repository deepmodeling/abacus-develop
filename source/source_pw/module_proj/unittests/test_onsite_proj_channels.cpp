#include "source_pw/module_proj/onsite_proj_channels.h"

#include <gtest/gtest.h>
#include <vector>

TEST(OnsiteProjChannels, RetainsSingleSWithOrWithoutTrailingZero)
{
    const std::vector<int> s_only = {1};
    const std::vector<int> empty_p = {1, 0};
    EXPECT_EQ(1, projectors::onsite_shell_count(s_only, 0));
    EXPECT_EQ(1, projectors::onsite_shell_count(s_only, -1));
    EXPECT_EQ(1, projectors::onsite_shell_count(empty_p, 0));
}

TEST(OnsiteProjChannels, IncludesHighestRequestedShellPerSpecies)
{
    const std::vector<int> sp = {2, 1};
    const std::vector<int> spd = {2, 1, 1};
    const std::vector<int> spdf = {4, 2, 2, 1};
    EXPECT_EQ(2, projectors::onsite_shell_count(sp, 1));
    EXPECT_EQ(3, projectors::onsite_shell_count(spd, 2));
    EXPECT_EQ(4, projectors::onsite_shell_count(spdf, 3));
    EXPECT_EQ(3, projectors::onsite_shell_count(spdf, 2));
    EXPECT_EQ(3, projectors::onsite_shell_count(spdf, -1));
}

TEST(OnsiteProjChannels, RejectsMissingOrNoncontiguousRadials)
{
    const std::vector<int> empty;
    const std::vector<int> no_f = {2, 1, 1, 0};
    const std::vector<int> missing_p = {1, 0, 1};
    EXPECT_EQ(0, projectors::onsite_shell_count(empty, -1));
    EXPECT_EQ(0, projectors::onsite_shell_count(no_f, 3));
    EXPECT_EQ(0, projectors::onsite_shell_count(no_f, 4));
    EXPECT_EQ(0, projectors::onsite_shell_count(no_f, -2));
    EXPECT_EQ(0, projectors::onsite_shell_count(missing_p, 2));
}
