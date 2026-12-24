#include "source_lcao/module_ri/streaming/distributed_fit.h"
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
}
