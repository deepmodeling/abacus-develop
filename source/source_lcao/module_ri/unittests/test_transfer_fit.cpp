#include "source_lcao/module_ri/streaming/transfer_solve.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Complex;
using namespace rirs::distributed;

TEST(TransferFit, ComplexWhiteningAndSolve)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    int devices = 0;
    check(cudaGetDeviceCount(&devices), "GPU count");
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    check(cudaSetDevice(device), "GPU assignment");
    const int n = 137;
    const int p = 79;
    const ProcessGrid shape(rank, size, n, p);
    Grid grid(shape);
    Tile<Complex> v(grid, n, n);
    // V = L L^H with L = 2 I + (1 + i) e_last e_first^T.
    const Complex corner(1., 1.);
    rirs::Matrix block(v.elements);
    for (int j = 0; j < v.cols; ++j)
        for (int i = 0; i < v.rows; ++i)
        {
            const int row = v.row(i);
            const int col = v.col(j);
            Complex& entry = block[i + size_t(j) * v.rows];
            if (row == col) entry = row == n - 1 ? 6. : 4.;
            if (row - col == n - 1) entry = 2. * corner;
            if (col - row == n - 1) entry = 2. * std::conj(corner);
        }
    v.load(block);
    rirs::Matrix packed;
    whiten(v, packed);
    Tile<Complex> t(grid, n, n);
    load_whitening(t, packed);
    Tile<Complex> rhs(grid, n, p);
    Tile<Complex> tmp(grid, n, p);
    Tile<Complex> inverse(grid, n, p);
    const std::vector<int> rows = grid.sampling_rows(n);
    rirs::Matrix input(rows.size() * p);
    for (int j = 0; j < p; ++j)
        for (size_t i = 0; i < rows.size(); ++i)
            input[i + rows.size() * j] = Complex(rows[i] * .03, .01 * (j + 1));
    rhs.redistribute(input.data(), true);
    product(tmp, t, rhs, CUBLAS_OP_C, CUBLAS_OP_N, 1., 0.);
    product(inverse, t, tmp, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    const rirs::Row scale(v.rows, 1.);
    solve(v, rhs, scale);
    rirs::Matrix output(input.size());
    rirs::Matrix direct(input.size());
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
    Parallel_Reduce::reduce_max(maximum);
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
    rirs::Matrix dg(ld * n);
    rirs::Matrix db(ld * p);
    rirs::Row scale(n);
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
    rirs::Matrix v(size_t(nr) * nc);
    rirs::Matrix dv(v.size());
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
    rirs::Matrix bar;
    rirs::Matrix* response = derivative ? &bar : nullptr;
    const double energy = solve_transfer(grid, n, p, scale, rows, v, response);
    if (!derivative) return energy;
    double sum = 0.;
    for (size_t i = 0; i < dg.size(); ++i) sum += std::real(std::conj(rows.gram[i]) * dg[i]);
    for (size_t i = 0; i < db.size(); ++i) sum += 2. * std::real(std::conj(rows.rhs[i]) * db[i]);
    for (size_t i = 0; i < dv.size(); ++i) sum += std::real(std::conj(bar[i]) * dv[i]);
    for (int row : owner) sum += rows.diagonal[row];
    Parallel_Reduce::reduce_all(sum);
    *derivative = sum;
    return energy;
}

TEST(TransferFit, ShiftedMetricAndRegularizerResponse)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    int devices = 0;
    check(cudaGetDeviceCount(&devices), "GPU count");
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    check(cudaSetDevice(device), "GPU assignment");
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
}
