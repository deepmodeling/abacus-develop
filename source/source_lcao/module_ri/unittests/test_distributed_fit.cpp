#include "source_lcao/module_ri/streaming/distributed_fit.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::distributed;

// Exercise the original two-column primal/adjoint derivative on the common operators.
Row solve_pair(Grid& grid, const Row& gram, const Row& rhs, int columns)
{
    Matrix a(grid, 2, 2);
    Matrix b(grid, 2, columns);
    Row local(a.elements);
    for (int j = 0; j < a.cols; ++j)
        for (int i = 0; i < a.rows; ++i) local[i + j * a.rows] = gram[a.row(i) + 2 * a.col(j)];
    const Row scales = diagonals(a, local);
    square_gram(a, local, &scales);
    factor(a, "pair factorization");
    Row values(b.elements);
    for (int j = 0; j < b.cols; ++j)
        for (int i = 0; i < b.rows; ++i) values[i + j * b.rows] = rhs[b.row(i) + 2 * b.col(j)];
    b.load(values);
    solve(a, b, scales);
    b.save(values);
    Row solution(rhs.size());
    for (int j = 0; j < b.cols; ++j)
        for (int i = 0; i < b.rows; ++i) solution[b.row(i) + 2 * b.col(j)] = values[i + j * b.rows];
    const int length = solution.size();
    Parallel_Reduce::reduce_all(solution.data(), length);
    return solution;
}

double loss(Grid& grid, double t)
{
    const Row z = solve_pair(grid, {1,t,t,2}, {2,3}, 1);
    return 4*z[0]+z[1];
}

double amplitude(int i)
{
    return (1. + (i % 13)) / 13.;
}

// L = 2I + e_last e_first^T couples the final, short column panel to the first.
void check_whitening(Grid& grid, int n)
{
    Matrix v(grid, n, n);
    Row values(v.elements);
    for (int j = 0; j < v.cols; ++j)
    {
        for (int i = 0; i < v.rows; ++i)
        {
            const int a = v.row(i);
            const int b = v.col(j);
            if (a == b) values[i + size_t(j) * v.rows] = a == n - 1 ? 5. : 4.;
            if (std::abs(a - b) == n - 1) values[i + size_t(j) * v.rows] = 2.;
        }
    }
    Row packed;
    v.load(values);
    whiten(v, packed);
    load_whitening(v, packed);
    v.save(values);
    double error = 0.;
    for (int j = 0; j < v.cols; ++j)
    {
        for (int i = 0; i < v.rows; ++i)
        {
            const int a = v.row(i);
            const int b = v.col(j);
            const double exact = a == b ? .5 : (b - a == n - 1 ? -.25 : 0.);
            error = std::max(error, std::abs(values[i + size_t(j) * v.rows] - exact));
        }
    }
    Parallel_Reduce::reduce_max(error);
    if (!grid.rank) std::printf("packed whitening error %.15g\n", error);
    check(!(error < 1e-12), "packed whitening");
}

void verify(int rank, int size, int m, int p, bool mp)
{
    const ProcessGrid shape(rank, size, m, p);
    Grid grid(shape, mp);
    EXPECT_EQ(grid.use_mp, mp);
    if (!mp && size > 1)
    {
        EXPECT_EQ(grid.blas != nullptr, rank == 0);
        EXPECT_EQ(grid.solver != nullptr, rank == 0);
        EXPECT_GE(grid.block, m);
        EXPECT_GE(grid.block, p);
    }
    const int repeats = 1;
    const int n = repeats * m;
    check_whitening(grid, p);
    if (m == 67)
    {
        const Row scaled = solve_pair(grid, {4,0,0,0.01}, {16,0.1}, 1);
        EXPECT_NEAR(scaled[0]*(1+lambda), 1., 1e-10);
        EXPECT_NEAR(scaled[1]*(1+lambda), 1000., 1e-10);
        const double t = .5;
        const double step = 1e-5;
        const Row zu = solve_pair(grid, {1,t,t,2}, {2,3,4,1}, 2);
        const double derivative = -2*t*(zu[2]*zu[1]+zu[3]*zu[0]);
        const double difference = (loss(grid,t+step)-loss(grid,t-step))/(2*step);
        EXPECT_NEAR(difference, derivative, 1e-7);
    }
    const std::vector<int> rows = grid.sampling_rows(n);
    const size_t ld = rows.size();
    if (!ld)
    {
        rirs::GPU gpu;
        EXPECT_EQ(gpu.multiply(2, 2, 0, {}, {}, false, true), Row(4));
        EXPECT_TRUE(gpu.multiply(0, 2, 2, {}, Row(4)).empty());
    }
    // Compare every tile to global coordinates before reversing the redistribution.
    {
        const int columns = 2093;
        Row sample(ld * columns);
        for (int j = 0; j < columns; ++j)
            for (size_t i = 0; i < ld; ++i) sample[i + ld * j] = rows[i] + size_t(n) * j;
        Matrix tiles(grid, n, columns);
        tiles.redistribute(sample.data(), true);
        Row copied;
        tiles.save(copied);
        double difference = 0.;
        for (int j = 0; j < tiles.cols; ++j)
            for (int i = 0; i < tiles.rows; ++i)
            {
                const double value = tiles.row(i) + size_t(n) * tiles.col(j);
                const double entry = copied[i + size_t(tiles.rows) * j];
                difference = std::max(difference, std::abs(entry - value));
            }
        Row roundtrip(sample.size());
        tiles.redistribute(roundtrip.data(), false);
        for (size_t i = 0; i < sample.size(); ++i)
            difference = std::max(difference, std::abs(roundtrip[i] - sample[i]));
        Parallel_Reduce::reduce_max(difference);
        if (!rank) std::printf("redistribution max error %.16g\n", difference);
        EXPECT_EQ(difference, 0.);
    }
    Row t;
    {
        Matrix v(grid, p, p);
        Row block_values(v.elements);
        for (int j = 0; j < v.cols; ++j)
        {
            for (int i = 0; i < v.rows; ++i)
            {
                if (v.row(i) == v.col(j)) block_values[i + size_t(j) * v.rows] = 4.;
            }
        }
        v.load(block_values);
        whiten(v, t);
    }
    Row x(ld * m);
    Row xd(ld * m);
    Row y(ld * p);
    for (size_t i = 0; i < ld; ++i)
    {
        x[i + ld * (rows[i] % m)] = 1.;
        xd[i + ld * (rows[i] % m)] = 2.;
        for (int q = 0; q < p; ++q)
        {
            y[i + ld * q] = amplitude(rows[i] % m) * amplitude(q);
        }
    }
    Row u;
    rirs::Buffer response;
    const double start = rirs::grid_seconds();
    const double energy = fit(grid, n, m, p, t, x, xd, y, &u, &response);
    const double elapsed = rirs::grid_seconds() - start;
    Row dv(response.capacity);
    download(dv.data(), response.data, dv.size());
    double sn = 0.;
    double sp = 0.;
    for (int i = 0; i < m; ++i) sn += amplitude(i) * amplitude(i);
    for (int i = 0; i < p; ++i) sp += amplitude(i) * amplitude(i);
    const double factor = 1. / (8 * (repeats + lambda));
    const double expected = 4 * repeats * repeats * factor * factor * sn * sp;
    double error = std::abs(energy / expected - 1.);
    for (size_t i = 0; i < ld; ++i)
    {
        const double a = amplitude(rows[i] % m);
        for (int j = 0; j < m; ++j)
        {
            const double value = j == rows[i] % m ? -2 * repeats * a * a * factor * factor * sp : 0.;
            error = std::max(error, std::abs(u[i + ld * j] - value));
        }
        for (int q = 0; q < p; ++q)
        {
            const double value = a * amplitude(q) * factor * repeats / (2 * (repeats + lambda));
            error = std::max(error, std::abs(xd[i + ld * (m + q)] - value));
        }
    }
    const int nr = local_count(p, grid.ir, grid.nr, grid.block);
    const int nc = local_count(p, grid.ic, grid.nc, grid.block);
    EXPECT_EQ(dv.size(), size_t(nr) * nc);
    for (int j = 0; j < nc; ++j)
    {
        const double b = amplitude(grid.global(j, grid.ic, grid.nc));
        for (int i = 0; i < nr; ++i)
        {
            const double a = amplitude(grid.global(i, grid.ir, grid.nr));
            const double value = -a * b * factor * factor * sn * repeats * repeats;
            error = std::max(error, std::abs(dv[i + size_t(j) * nr] - value));
        }
    }
    Parallel_Reduce::reduce_max(error);
    if (!rank) std::printf("distributed fit %d ranks, energy %.16g, max error %.16g\n", size, energy, error);
    if (!rank) std::printf("fit and metric response seconds %.9g\n", elapsed);
    check(!(error < 1e-10), "analytic distributed adjoint");
}
}

// In the explicit failure run, peers enter a collective while rank 1 fails.
TEST(DistributedFit, PropagateRankFailure)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    const bool inject = rank == 1 && std::getenv("RIRS_TEST_RANK_FAILURE");
    check(inject, "injected rank failure");
    int participants = 1;
    Parallel_Reduce::reduce_all(participants);
    EXPECT_EQ(participants, size);
}

TEST(DistributedFit, WhiteningAndAdjointWithPartialPanels)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    int devices = 0;
    check(cudaGetDeviceCount(&devices), "GPU count");
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    check(cudaSetDevice(device), "GPU assignment");
    const bool mp = mp_available && size > 1;
    verify(rank, size, 67, 53, mp);
    verify(rank, size, 2059, 2051, mp);
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    if (size == 1) verify(rank, size, 67, 53, true);
    else verify(rank, size, 67, 53, false);
#endif
}
