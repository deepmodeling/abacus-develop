#include "source_lcao/module_ri/streaming/transfer_solve.h"
#include "source_base/parallel_comm.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs::distributed;
using rirs::Complex;

template<class T>
double verify_transfer(Grid& grid, T phase)
{
    // V = 4 I, G = I. Use partial tiles and real or complex inputs specific
    // to each group, so a world reduction or a misplaced panel is observable.
    const int n = 137;
    const int p = 75;
    const std::vector<int> owner = grid.sampling_rows(n);
    const size_t ld = owner.size();
    TransferRows<T> rows;
    rows.gram.resize(ld * n);
    rows.rhs.resize(ld * p);
    for (size_t i = 0; i < ld; ++i)
    {
        const int k = owner[i];
        rows.gram[i + ld * k] = 1.;
        if (k < p) rows.rhs[i + ld * k] = phase;
    }
    const int nr = local_count(p, grid.ir, grid.nr, grid.block);
    const int nc = local_count(p, grid.ic, grid.nc, grid.block);
    std::vector<T> metric(size_t(nr) * nc);
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i)
            if (grid.global(i, grid.ir, grid.nr) == grid.global(j, grid.ic, grid.nc))
                metric[i + size_t(j) * nr] = 4.;
    std::vector<T> adjoint;
    const rirs::Row scale(n, 1.);
    const double energy = solve_transfer(grid, n, p, scale, rows, metric, &adjoint);
    const double inverse = 1. / (1. + lambda);
    const T rhs = .25 * phase * inverse * inverse;
    const double diagonal = std::real(std::conj(phase) * rhs);
    double error = std::abs(energy - p * diagonal);
    for (size_t i = 0; i < ld; ++i)
    {
        const int k = owner[i];
        for (int j = 0; j < p; ++j)
        {
            const T expected = k == j ? rhs : T();
            error = std::max(error, std::abs(rows.rhs[i + ld * j] - expected));
        }
        for (int j = 0; j < n; ++j)
        {
            const double expected = k == j && j < p ? diagonal * (1. - 2. * inverse) : 0.;
            error = std::max(error, std::abs(rows.gram[i + ld * j] - expected));
        }
    }
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i)
        {
            const bool same = grid.global(i, grid.ir, grid.nr) == grid.global(j, grid.ic, grid.nc);
            const double expected = same ? -.25 * diagonal : 0.;
            error = std::max(error, std::abs(adjoint[i + size_t(j) * nr] - expected));
        }
    Parallel::reduce_max(error, grid.domain);
    return error;
}

TEST(TransferSolve, IndependentRealAndComplexGroups)
{
    const Parallel::ParaWorld parent = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    int devices = 0;
    check(cudaGetDeviceCount(&devices), "GPU count");
    ASSERT_GT(devices, 0);
    const int device = parent.rank() % devices;
    check(cudaSetDevice(device), "GPU assignment");
    const int ranks = parent.size();
    for (int width = 1; width <= ranks; ++width)
    {
        if (ranks % width || (width != 1 && width != 2 && width != 4 && width != ranks)) continue;
        MPICommGroup groups(parent.comm());
        const int count = ranks / width;
        groups.divide_group_comm(count);
        ProcessGrid shape = fit_layout(groups.rank_in_group, width, 137, 75);
        shape.comm = groups.group_comm;
        Grid grid(shape);
        if (width == 1)
        {
            EXPECT_FALSE(grid.use_mp);
            EXPECT_TRUE(grid.solver);
            EXPECT_LT(grid.cyclic, 0);
            EXPECT_LT(grid.slabs, 0);
        }
        const double value = 1. + .125 * groups.my_group;
        const Complex phase(value, -.375);
        const double real = verify_transfer(grid, value);
        const double complex_error = verify_transfer(grid, phase);
        if (!grid.rank)
            std::printf("RIRS_TEST,width=%d,group=%d,real=%.16g,complex=%.16g\n",
                        width, groups.my_group, real, complex_error);
        EXPECT_LT(real, 1.e-11);
        EXPECT_LT(complex_error, 1.e-11);
        if (groups.my_group % 2)
        {
            const double extra = verify_transfer(grid, -value);
            EXPECT_LT(extra, 1.e-11);
        }
    }
}
} // namespace
