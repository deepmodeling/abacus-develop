#include "../exx_distribution.h"
#include <RI/distribute/Distribute_Equally.h>
#include <gtest/gtest.h>

namespace
{
struct Cell
{
    struct Atom
    {
        int nw;
    };
    int nat = 8;
    int ntype = 2;
    Atom atoms[2] = {{8}, {1}};
    int iat2it[8] = {0, 0, 0, 0, 1, 1, 1, 1};
};

const std::vector<std::vector<std::vector<int>>> basis = {{{1, 2}}, {{1}}};
const std::vector<int> atoms = {0, 1, 2, 3, 4, 5, 6, 7};

TEST(ExxDistribution, SingleSpecies)
{
    Cell cell;
    cell.ntype = 1;
    std::fill_n(cell.iat2it, 8, 0);
    RI::Exx<int, int, 3, double> exx;
    const ExxDistribution plan(cell, basis, exx);
    const std::array<int, 3> period = {3, 1, 1};
    EXPECT_EQ(plan.split(MPI_COMM_WORLD, period),
              RI::Distribute_Equally::distribute_atoms_periods(MPI_COMM_WORLD, atoms, period, 2, false));
}

double variance(const ExxDistribution::Lists& lists)
{
    double load = 0;
    for (int i : lists.first)
    {
        for (const std::pair<int, std::array<int, 3>>& j : lists.second.front())
        {
            load += (i < 4 ? 16 : 1) * (j.first < 4 ? 16 : 1);
        }
    }
    double sums[] = {load, load * load};
    MPI_Allreduce(MPI_IN_PLACE, sums, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    return sums[1] / size - (sums[0] / size) * (sums[0] / size);
}

TEST(ExxDistribution, MixedSpecies)
{
    RI::Exx<int, int, 3, double> exx;
    const ExxDistribution plan(Cell{}, basis, exx);
    for (int n : {1, 3})
    {
        const std::array<int, 3> period = {n, 1, 1};
        const ExxDistribution::Lists lists = plan.split(MPI_COMM_WORLD, period);
        std::vector<int> counts(64 * n);
        for (int i : lists.first)
        {
            for (const std::pair<int, std::array<int, 3>>& j : lists.second.front())
            {
                ++counts.at((8 * i + j.first) * n + (j.second[0] + n) % n);
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, counts.data(), counts.size(), MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        EXPECT_EQ(counts, std::vector<int>(64 * n, 1));
#if __has_include(<RI/parallel/Parallel_LRI_Equally_Weighted.h>)
        int size;
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        if (size == 4)
        {
            std::array<int, 8> local_images{};
            for (const std::pair<int, std::array<int, 3>>& j : lists.second.front())
            {
                ++local_images.at(j.first);
            }
            for (int count : local_images)
            {
                EXPECT_TRUE(count == 0 || count == n);
            }
            const ExxDistribution::Lists original =
                RI::Distribute_Equally::distribute_atoms_periods(MPI_COMM_WORLD, atoms, period, 2, false);
            const double reference = variance(original);
            EXPECT_LT(variance(lists), reference);
        }
#endif
    }
}
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);
    const int status = RUN_ALL_TESTS();
    MPI_Finalize();
    return status;
}
