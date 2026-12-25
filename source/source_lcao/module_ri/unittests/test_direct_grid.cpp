#include "source_lcao/module_ri/ri_rs/direct_grid.h"
#include <gtest/gtest.h>

namespace
{
// The scalar reference runs over physical atoms and row ids, independently
// of panel sizes, owner order and the presence of empty ranks.
void check_center_sum(int n, int atoms, int cap)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int size = world.size();
    const int m = 2;
    const int p = 3;
    const rirs::distributed::ProcessGrid shape(rank, size, n, p);
    const std::vector<int> ids = shape.sampling_rows(n);
    const int owned = ids.size();
    const int sum = atoms * (atoms + 1) / 2;
    for (int mode = 0; mode < 3; ++mode)
    {
        const bool reverse = mode != 0;
        const bool ionic = mode == 2;
        const int in = reverse ? m + p : m;
        const int out = ionic ? 0 : (reverse ? m : p);
        const rirs::DirectGrid grid(shape, MPI_COMM_WORLD, n, m, p, cap, reverse, ionic);
        rirs::Row xd(in * owned);
        rirs::Row received(out * owned);
        rirs::Row force(atoms);
        for (int j = 0; j < in; ++j)
            for (int i = 0; i < owned; ++i)
                xd[i + j * owned] = ids[i] + 1 + 10 * j;
        grid.integrate(atoms, xd, received, [&](int atom, int rows, const rirs::Row& input, rirs::Row& output) {
            EXPECT_LE(rows, cap);
            for (int i = 0; i < rows; ++i)
            {
                const double last = input[i + rows * (in - 1)];
                if (ionic) force[atom] += last;
                for (int j = 0; j < out; ++j)
                    output[i + j * rows] += (atom + 1) * (input[i] + last + j);
            }
        });
        for (int j = 0; j < out; ++j)
            for (int i = 0; i < owned; ++i)
                EXPECT_EQ(received[i + j * owned], sum * (2 * (ids[i] + 1) + 10 * (in - 1) + j));
        if (ionic)
        {
            rirs::sum_matrix(force.data(), force.size(), MPI_COMM_WORLD);
            for (double f : force) EXPECT_EQ(f, n * (n + 1) / 2 + n * 10 * (in - 1));
        }
    }
}
}

TEST(DirectGrid, UnevenPanelsAndMultipleCenterRounds)
{
    check_center_sum(519, 9, 73);
    check_center_sum(1, 9, 1);
}

TEST(DirectGrid, EmptyRowsAndCenters)
{
    check_center_sum(2, 1, 1);
}
