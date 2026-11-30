#include "gtest/gtest.h"

#include "../para_setup.h"

#include <cstdlib>

TEST(ParaSetupTest, DivideMpiGroupsSerial)
{
    int procs_in_group;
    int my_group;
    int rank_in_group;
    Parallel::divide_mpi_groups(1, 1, 0, false, procs_in_group, my_group, rank_in_group);
    EXPECT_EQ(procs_in_group, 1);
    EXPECT_EQ(my_group, 0);
    EXPECT_EQ(rank_in_group, 0);
}

TEST(ParaSetupTest, DivideMpiGroupsEven)
{
    // 8 procs, 4 groups -> 2 procs per group
    int procs_in_group;
    int my_group;
    int rank_in_group;
    Parallel::divide_mpi_groups(8, 4, 3, true, procs_in_group, my_group, rank_in_group);
    EXPECT_EQ(procs_in_group, 2);
    EXPECT_EQ(my_group, 1);
    EXPECT_EQ(rank_in_group, 1);
}

TEST(ParaSetupTest, DivideMpiGroupsUneven)
{
    // 7 processes, 3 groups: group 0 has 3 processes, groups 1 and 2 have 2 each.
    int procs_in_group;
    int my_group;
    int rank_in_group;

    Parallel::divide_mpi_groups(7, 3, 2, false, procs_in_group, my_group, rank_in_group);
    EXPECT_EQ(procs_in_group, 3);
    EXPECT_EQ(my_group, 0);
    EXPECT_EQ(rank_in_group, 2);

    Parallel::divide_mpi_groups(7, 3, 6, false, procs_in_group, my_group, rank_in_group);
    EXPECT_EQ(procs_in_group, 2);
    EXPECT_EQ(my_group, 2);
    EXPECT_EQ(rank_in_group, 1);
}

TEST(ParaSetupTest, DivideMpiGroupsRank0)
{
    int procs_in_group;
    int my_group;
    int rank_in_group;
    Parallel::divide_mpi_groups(12, 4, 0, true, procs_in_group, my_group, rank_in_group);
    EXPECT_EQ(procs_in_group, 3);
    EXPECT_EQ(my_group, 0);
    EXPECT_EQ(rank_in_group, 0);
}

TEST(ParaSetupDeathTest, RejectsInvalidGroupCount)
{
    int procs_in_group;
    int my_group;
    int rank_in_group;
    EXPECT_EXIT(
        Parallel::divide_mpi_groups(4, 0, 0, false, procs_in_group, my_group, rank_in_group),
        ::testing::ExitedWithCode(EXIT_FAILURE), "Cannot divide 4 processes into 0 groups");
    EXPECT_EXIT(
        Parallel::divide_mpi_groups(4, 5, 0, false, procs_in_group, my_group, rank_in_group),
        ::testing::ExitedWithCode(EXIT_FAILURE), "Cannot divide 4 processes into 5 groups");
}

TEST(ParaSetupDeathTest, RejectsUnevenSplitWhenEvenRequired)
{
    int procs_in_group;
    int my_group;
    int rank_in_group;
    EXPECT_EXIT(
        Parallel::divide_mpi_groups(3, 2, 0, true, procs_in_group, my_group, rank_in_group),
        ::testing::ExitedWithCode(EXIT_FAILURE), "3 processes not evenly divisible by 2 groups");
}
