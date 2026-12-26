#include "../exx_distribution.h"
#include "source_base/parallel_reduce.h"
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

void check_ownership(RI::Exx<int, int, 3, double>& exx, const ExxDistribution::Lists& expected)
{
    std::map<int, std::array<double, 3>> positions;
    for (int i : atoms)
    {
        positions[i] = {double(i), 0, 0};
    }
    exx.set_parallel(MPI_COMM_WORLD, positions, {}, {1, 1, 1});
    const RI::Label::Aab_Aab label = RI::Label::Aab_Aab::a01b01_a2b01;
    EXPECT_EQ(exx.lri.parallel->list_A.at(label).a01, expected.first);
    EXPECT_EQ(exx.lri.parallel->list_A.at(label).b01, expected.second.front());
}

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
    check_ownership(exx, plan.split(MPI_COMM_WORLD, {1, 1, 1}));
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
    Parallel_Reduce::reduce_all(sums, 2);
    const int size = RI::MPI_Wrapper::mpi_get_size(MPI_COMM_WORLD);
    return sums[1] / size - (sums[0] / size) * (sums[0] / size);
}

TEST(ExxDistribution, MixedSpecies)
{
    RI::Exx<int, int, 3, double> exx;
    const ExxDistribution plan(Cell{}, basis, exx);
    check_ownership(exx, plan.split(MPI_COMM_WORLD, {1, 1, 1}));
    std::vector<int> gaussian_atoms;
    std::vector<std::pair<int, std::array<int, 3>>> gaussian_images;
    for (int n : {1, 3})
    {
        const std::array<int, 3> period = {n, 1, 1};
        const ExxDistribution::Lists lists = plan.split(MPI_COMM_WORLD, period);
        ExxDistribution::assign_ewald(lists, gaussian_atoms, gaussian_images);
        EXPECT_EQ(gaussian_atoms, lists.first);
        EXPECT_EQ(gaussian_images, lists.second.front());
        std::vector<int> counts(64 * n);
        for (int i : lists.first)
        {
            for (const std::pair<int, std::array<int, 3>>& j : lists.second.front())
            {
                ++counts.at((8 * i + j.first) * n + (j.second[0] + n) % n);
            }
        }
        Parallel_Reduce::reduce_all(counts.data(), counts.size());
        EXPECT_EQ(counts, std::vector<int>(64 * n, 1));
#if __has_include(<RI/parallel/Parallel_LRI_Equally_Weighted.h>)
        const int size = RI::MPI_Wrapper::mpi_get_size(MPI_COMM_WORLD);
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
