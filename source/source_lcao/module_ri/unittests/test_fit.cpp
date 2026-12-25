#include "../ri_rs/fit.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <vector>
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::distributed;
using Complex = std::complex<double>;
using ComplexMatrix = std::vector<Complex>;

void select_device(int rank)
{
    int devices = 0;
    check(cudaGetDeviceCount(&devices), "GPU count");
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    check(cudaSetDevice(device), "GPU assignment");
}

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
    const int length = rirs::dimension(solution.size());
    Parallel::reduce_all(solution.data(), length, grid.domain);
    return solution;
}

double loss(Grid& grid, double t)
{
    const Row z = solve_pair(grid, {1, t, t, 2}, {2, 3}, 1);
    return 4 * z[0] + z[1];
}

double amplitude(int i)
{
    return (1. + (i % 13)) / 13.;
}

// V = L L^H with L = 2 I + corner * e_last e_first^T spans the short final panel.
template<class T>
void check_whitening(Tile<T>& v, Tile<T>& t, T corner, T conjugate)
{
    const int last = v.m - 1;
    const double end = 4. + std::norm(corner);
    std::vector<T> values(v.elements);
    for (int j = 0; j < v.cols; ++j)
        for (int i = 0; i < v.rows; ++i)
        {
            const int row = v.row(i);
            const int col = v.col(j);
            T& entry = values[i + size_t(j) * v.rows];
            if (row == col) entry = row == last ? end : 4.;
            if (row - col == last) entry = 2. * corner;
            if (col - row == last) entry = 2. * conjugate;
        }
    std::vector<T> packed;
    v.load(values);
    whiten(v, packed);
    load_whitening(t, packed);
    t.save(values);
    double error = 0.;
    for (int j = 0; j < t.cols; ++j)
        for (int i = 0; i < t.rows; ++i)
        {
            const int row = t.row(i);
            const int col = t.col(j);
            T exact = row == col ? .5 : 0.;
            if (col - row == last) exact = -.25 * conjugate;
            error = std::max(error, std::abs(values[i + size_t(j) * t.rows] - exact));
        }
    Parallel::reduce_max(error, t.grid.domain);
    EXPECT_LT(error, 1e-12);
}

void verify(int rank, int size, int n, int p, bool mp)
{
    const ProcessGrid shape(rank, size, n, p);
    Grid grid(shape, mp);
    EXPECT_EQ(grid.use_mp, mp);
    if (!mp && size > 1)
    {
        EXPECT_EQ(grid.blas != nullptr, rank == 0);
        EXPECT_EQ(grid.solver != nullptr, rank == 0);
        EXPECT_GE(grid.block, n);
        EXPECT_GE(grid.block, p);
    }
    {
        Matrix v(grid, p, p);
        check_whitening(v, v, 1., 1.);
    }
    if (n == 67)
    {
        const Row scaled = solve_pair(grid, {4, 0, 0, 0.01}, {16, 0.1}, 1);
        EXPECT_NEAR(scaled[0] * (1 + lambda), 1., 1e-10);
        EXPECT_NEAR(scaled[1] * (1 + lambda), 1000., 1e-10);
        const double t = .5;
        const double step = 1e-5;
        const Row zu = solve_pair(grid, {1, t, t, 2}, {2, 3, 4, 1}, 2);
        const double derivative = -2 * t * (zu[2] * zu[1] + zu[3] * zu[0]);
        const double right = t + step;
        const double left = t - step;
        const double difference = (loss(grid, right) - loss(grid, left)) / (2 * step);
        EXPECT_NEAR(difference, derivative, 1e-7);
    }
    const std::vector<int> rows = grid.sampling_rows(n);
    const size_t ld = rows.size();
    {
        rirs::GPU gpu;
        EXPECT_EQ(gpu.multiply(2, 2, 0, {}, {}, false, true), Row(4));
        EXPECT_TRUE(gpu.multiply(0, 2, 2, {}, Row(4), false, false).empty());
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
        Parallel::reduce_max(difference, grid.domain);
        EXPECT_EQ(difference, 0.);
    }
    Row t;
    {
        Matrix v(grid, p, p);
        Row block_values(v.elements);
        for (int j = 0; j < v.cols; ++j)
            for (int i = 0; i < v.rows; ++i)
                if (v.row(i) == v.col(j)) block_values[i + size_t(j) * v.rows] = 4.;
        v.load(block_values);
        whiten(v, t);
    }
    Row x(ld * n);
    Row xd(ld * n);
    Row y(ld * p);
    for (size_t i = 0; i < ld; ++i)
    {
        x[i + ld * rows[i]] = 1.;
        xd[i + ld * rows[i]] = 2.;
        for (int q = 0; q < p; ++q) y[i + ld * q] = amplitude(rows[i]) * amplitude(q);
    }
    Row u;
    rirs::Buffer response;
    const double energy = fit(grid, n, n, p, t, x, xd, y, &u, &response);
    Row dv(response.capacity);
    download(dv.data(), response.data, dv.size());
    double sn = 0.;
    double sp = 0.;
    for (int i = 0; i < n; ++i) sn += amplitude(i) * amplitude(i);
    for (int i = 0; i < p; ++i) sp += amplitude(i) * amplitude(i);
    const double factor = 1. / (8 * (1. + lambda));
    const double expected = 4 * factor * factor * sn * sp;
    double error = std::abs(energy / expected - 1.);
    for (size_t i = 0; i < ld; ++i)
    {
        const double a = amplitude(rows[i]);
        for (int j = 0; j < n; ++j)
        {
            const double value = j == rows[i] ? -2 * a * a * factor * factor * sp : 0.;
            error = std::max(error, std::abs(u[i + ld * j] - value));
        }
        for (int q = 0; q < p; ++q)
        {
            const double value = a * amplitude(q) * factor / (2 * (1. + lambda));
            error = std::max(error, std::abs(xd[i + ld * (n + q)] - value));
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
            const double value = -a * b * factor * factor * sn;
            error = std::max(error, std::abs(dv[i + size_t(j) * nr] - value));
        }
    }
    Parallel::reduce_max(error, grid.domain);
    EXPECT_LT(error, 1e-10);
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
    ASSERT_NO_FATAL_FAILURE(select_device(rank));
    const bool mp = mp_available && size > 1;
    verify(rank, size, 67, 53, mp);
    verify(rank, size, 2059, 2051, mp);
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    const bool alternate = !mp;
    verify(rank, size, 67, 53, alternate);
#endif
}

TEST(TransferFit, ComplexWhiteningAndSolve)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    ASSERT_NO_FATAL_FAILURE(select_device(rank));
    const int n = 137;
    const int p = 79;
    const ProcessGrid shape(rank, size, n, p);
    Grid grid(shape);
    Tile<Complex> v(grid, n, n);
    Tile<Complex> t(grid, n, n);
    const Complex corner(1., 1.);
    const Complex conjugate = std::conj(corner);
    check_whitening(v, t, corner, conjugate);
    Tile<Complex> rhs(grid, n, p);
    Tile<Complex> tmp(grid, n, p);
    Tile<Complex> inverse(grid, n, p);
    const std::vector<int> rows = grid.sampling_rows(n);
    ComplexMatrix input(rows.size() * p);
    for (int j = 0; j < p; ++j)
        for (size_t i = 0; i < rows.size(); ++i)
            input[i + rows.size() * j] = Complex(rows[i] * .03, .01 * (j + 1));
    rhs.redistribute(input.data(), true);
    product(tmp, t, rhs, CUBLAS_OP_C, CUBLAS_OP_N, 1., 0.);
    product(inverse, t, tmp, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    const Row scale(v.rows, 1.);
    solve(v, rhs, scale);
    ComplexMatrix output(input.size());
    ComplexMatrix direct(input.size());
    inverse.redistribute(output.data(), false);
    rhs.redistribute(direct.data(), false);
    double maximum = 0.;
    for (int j = 0; j < p; ++j)
        for (size_t i = 0; i < rows.size(); ++i)
        {
            const size_t pos = i + rows.size() * j;
            const Complex first(0., .01 * (j + 1));
            const Complex last((n - 1) * .03, .01 * (j + 1));
            const Complex end = .25 * last - .125 * corner * first;
            Complex exact = .25 * input[pos];
            if (!rows[i]) exact -= .5 * std::conj(corner) * end;
            if (rows[i] == n - 1) exact = end;
            maximum = std::max(maximum, std::abs(output[pos] - exact));
            maximum = std::max(maximum, std::abs(direct[pos] - exact));
        }
    Parallel::reduce_max(maximum, grid.domain);
    EXPECT_LT(maximum, 1.e-12);
}

double loss(Grid& grid, double t, double* derivative)
{
    const int n = 5;
    const int p = 3;
    const std::vector<int> owner = grid.sampling_rows(n);
    const size_t ld = owner.size();
    TransferRows<Complex> rows;
    rows.gram.resize(ld * n);
    rows.rhs.resize(ld * p);
    ComplexMatrix dg(ld * n);
    ComplexMatrix db(ld * p);
    Row scale(n);
    for (int k = 0; k < n; ++k) scale[k] = 1. / std::sqrt(2. + k + t);
    for (size_t i = 0; i < ld; ++i)
    {
        const int k = owner[i];
        for (int j = 0; j < n; ++j)
        {
            const size_t pos = i + ld * j;
            dg[pos] = Complex(.1, .03 * (j - k));
            rows.gram[pos] = Complex(0., .04 * (j - k)) + t * dg[pos];
            if (k == j) rows.gram[pos] += 2. + k;
        }
        for (int j = 0; j < p; ++j)
        {
            const size_t pos = i + ld * j;
            db[pos] = Complex(.2 * j, .1 * k);
            rows.rhs[pos] = Complex(1. + .07 * k, .05 * j) + t * db[pos];
        }
    }
    const int nr = local_count(p, grid.ir, grid.nr, grid.block);
    const int nc = local_count(p, grid.ic, grid.nc, grid.block);
    ComplexMatrix v(size_t(nr) * nc);
    ComplexMatrix dv(v.size());
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i)
        {
            const int row = grid.global(i, grid.ir, grid.nr);
            const int col = grid.global(j, grid.ic, grid.nc);
            const size_t pos = i + size_t(j) * nr;
            dv[pos] = Complex(.13, .1 * (row - col));
            v[pos] = t * dv[pos] + Complex(0., .15 * (row - col));
            if (row == col) v[pos] += 1.5 + col;
        }
    ComplexMatrix bar;
    ComplexMatrix* response = derivative ? &bar : nullptr;
    const ComplexMatrix packed = transfer_whitening(grid, p, v);
    const double energy = solve_transfer(grid, n, p, scale, rows, packed, response);
    if (!derivative) return energy;
    double sum = 0.;
    for (size_t i = 0; i < dg.size(); ++i) sum += std::real(std::conj(rows.gram[i]) * dg[i]);
    for (size_t i = 0; i < db.size(); ++i) sum += 2. * std::real(std::conj(rows.rhs[i]) * db[i]);
    for (size_t i = 0; i < dv.size(); ++i) sum += std::real(std::conj(bar[i]) * dv[i]);
    for (int row : owner) sum += rows.diagonal[row];
    Parallel::reduce_all(sum, grid.domain);
    *derivative = sum;
    return energy;
}

TEST(TransferFit, ShiftedMetricAndRegularizerResponse)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    ASSERT_NO_FATAL_FAILURE(select_device(rank));
    const ProcessGrid shape(rank, size, 5, 3);
    Grid grid(shape);
    const double h = 1.e-3;
    const double two = 2. * h;
    const double minus = -h;
    const double negative = -two;
    const double l2 = loss(grid, negative, nullptr);
    const double l1 = loss(grid, minus, nullptr);
    const double r1 = loss(grid, h, nullptr);
    const double r2 = loss(grid, two, nullptr);
    double analytic;
    loss(grid, 0., &analytic);
    const double numerical = (l2 - 8. * l1 + 8. * r1 - r2) / (12. * h);
    EXPECT_NEAR(numerical, analytic, 2.e-10);
}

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
    Row x(ld * n);
    Row y(ld * p);
    for (size_t i = 0; i < ld; ++i)
    {
        const int k = owner[i];
        x[i + ld * k] = 1.;
        rows.gram[i + ld * k] = 1.;
        if (k >= p) continue;
        y[i + ld * k] = std::abs(phase);
        rows.rhs[i + ld * k] = phase;
    }
    const int nr = local_count(p, grid.ir, grid.nr, grid.block);
    const int nc = local_count(p, grid.ic, grid.nc, grid.block);
    Row diagonal_metric(size_t(nr) * nc);
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i)
            if (grid.global(i, grid.ir, grid.nr) == grid.global(j, grid.ic, grid.nc))
                diagonal_metric[i + size_t(j) * nr] = 4.;
    std::vector<T> metric(diagonal_metric.begin(), diagonal_metric.end());
    std::vector<T> adjoint;
    const Row scale(n, 1.);
    // The same identity Gram at Gamma uses XD = X and a real RHS.
    // A global phase changes neither the energy nor the Gram response.
    Row xd = x;
    Row u;
    Row t;
    {
        Matrix v(grid, p, p);
        v.load(diagonal_metric);
        whiten(v, t);
    }
    const double gamma_energy = fit(grid, n, n, p, t, x, xd, y, &u, nullptr);
    const std::vector<T> packed = transfer_whitening(grid, p, metric);
    const double energy = solve_transfer(grid, n, p, scale, rows, packed, &adjoint);
    EXPECT_NEAR(gamma_energy, energy, 1.e-11);
    const double inverse = 1. / (1. + lambda);
    const T rhs = .25 * phase * inverse * inverse;
    const double diagonal = std::real(std::conj(phase) * rhs);
    double error = std::abs(energy - p * diagonal);
    for (size_t i = 0; i < ld; ++i)
    {
        const int k = owner[i];
        const size_t index = i + ld * k;
        const double same_cell = std::real(rows.gram[index]) + rows.diagonal[k];
        error = std::max(error, std::abs(same_cell - u[index]));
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
    ASSERT_NO_FATAL_FAILURE(select_device(parent.rank()));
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
        EXPECT_LT(real, 1.e-11);
        EXPECT_LT(complex_error, 1.e-11);
        if (groups.my_group % 2)
        {
            const double negative = -value;
            const double extra = verify_transfer(grid, negative);
            EXPECT_LT(extra, 1.e-11);
        }
    }
}
} // namespace
