#ifndef DIAGO_PPCG_TEST_PROBLEM_H
#define DIAGO_PPCG_TEST_PROBLEM_H

// Small analytical problems and regressions for the CPU PPCG solver.
#include "test_ppcg_operator.h"
#ifdef __MPI
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <vector>

using T = std::complex<double>;
using Real = double;
using CPU = base_device::DEVICE_CPU;
using Solver = hsolver::DiagoPPCG<T, CPU>;

namespace ppcg_test
{
#ifdef __MPI
inline ModuleBase::CommunicationDomain pool_domain()
{
    ModuleBase::CommunicationDomain pool;
    pool.initialize(POOL_WORLD);
    return pool;
}
#endif

using T = std::complex<double>;
template <typename Scalar>
inline void dense_h_multiply(
    const Scalar *matrix,
    int n,
    const Scalar *in,
    Scalar *out,
    int ld,
    int count)
{
    for (int band = 0; band < count; ++band)
    {
        for (int row = 0; row < n; ++row)
        {
            Scalar sum(0);
            for (int col = 0; col < n; ++col)
            {
                sum += matrix[row + col * n] * in[col + band * ld];
            }
            out[row + band * ld] = sum;
        }
    }
}
} // namespace ppcg_test

namespace
{
// H = Q diag(lambda * weight) Q^H, S = Q diag(weight) Q^H,
// with Fourier Q: complex dense matrices with independently known eigenvalues.
class Problem : public hsolver::HSOperator<T, CPU>
{
  public:
    int n;
    int bands;
    int ld;
    std::vector<T> h;
    std::vector<T> s;
    std::vector<T> psi;
    std::vector<double> values;
    std::vector<double> exact;
    std::vector<double> thresholds;
    std::vector<double> prec;
    mutable int h_calls = 0;
    bool invalid_final = false;

    Problem(int dimension, int band_count, int padding) : n(dimension), bands(band_count)
    {
        ld = n + padding;
        const int matrix_size = n * n;
        const int vector_size = ld * bands;
        h.assign(matrix_size, T(0));
        s.assign(matrix_size, T(0));
        psi.assign(vector_size, T(0));
        values.resize(bands);
        exact.resize(n);
        thresholds.assign(bands, 1e-10);
        prec.assign(n, 1.0);
        std::mt19937 rng(42);
        std::uniform_real_distribution<double> random(-1.0, 1.0);
        for (int band = 0; band < bands; ++band)
        {
            for (int row = 0; row < n; ++row)
            {
                const double real_sample = random(rng);
                const double imaginary_sample = random(rng);
                psi[row + band * ld] = T(real_sample, imaginary_sample);
            }
        }
        for (int row = 0; row < n; ++row)
        {
            exact[row] = row + 1;
            h[row + row * n] = exact[row];
            s[row + row * n] = 1.0;
        }
    }

    void dense_spectrum(bool generalized, bool repeated)
    {
        std::vector<double> weights(n, 1.0);
        for (int k = 0; k < n; ++k)
        {
            exact[k] = repeated ? double(k / 2) - 2.0 : double(k) - 2.0;
            if (generalized)
            {
                weights[k] = 0.5 + 0.15 * k;
            }
        }
        rotate_spectrum(weights);
        for (int row = 0; row < n; ++row)
        {
            prec[row] = 1.0 + row;
        }
    }
    void rotate_spectrum(const std::vector<double> &weights)
    {
        const double pi = std::acos(-1.0);
        std::fill(h.begin(), h.end(), T(0));
        std::fill(s.begin(), s.end(), T(0));
        for (int k = 0; k < n; ++k)
        {
            const double weight = weights[k];
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const double phase = 2.0 * pi * k * (row - col) / n;
                    const T product = T(std::cos(phase), std::sin(phase)) / double(n);
                    h[row + col * n] += exact[k] * weight * product;
                    s[row + col * n] += weight * product;
                }
            }
        }
    }

    void update_k(const int) override {}
    void hpsi(
        const T *in,
        T *out,
        int leading,
        int count) const override
    {
        ++h_calls;
        ppcg_test::dense_h_multiply(h.data(), n, in, out, leading, count);
        if (invalid_final && h_calls >= 2)
        {
            out[0] = std::numeric_limits<double>::quiet_NaN();
        }
    }
    void spsi(
        const T *in,
        T *out,
        int leading,
        int count) const override
    {
        ppcg_test::dense_h_multiply(s.data(), n, in, out, leading, count);
    }
    double solve(Solver &solver)
    {
        return solver.diag(*this, ld, bands, n, psi.data(), values.data(), thresholds, prec.data());
    }
    void check(double residual_tolerance, double overlap_tolerance) const
    {
        const int vector_size = ld * bands;
        std::vector<T> hx(vector_size, T(0));
        std::vector<T> sx(vector_size, T(0));
        ppcg_test::dense_h_multiply(h.data(), n, psi.data(), hx.data(), ld, bands);
        ppcg_test::dense_h_multiply(s.data(), n, psi.data(), sx.data(), ld, bands);
        for (int band = 0; band < bands; ++band)
        {
            EXPECT_NEAR(values[band], exact[band], 1e-8);
            double residual = 0.0;
            for (int row = 0; row < n; ++row)
            {
                const int index = row + band * ld;
                residual += std::norm(hx[index] - values[band] * sx[index]);
            }
            EXPECT_LT(std::sqrt(residual), residual_tolerance);
            for (int other = 0; other < bands; ++other)
            {
                T overlap(0);
                for (int row = 0; row < n; ++row)
                {
                    overlap += std::conj(psi[row + other * ld]) * sx[row + band * ld];
                }
                const T expected = other == band ? T(1) : T(0);
                EXPECT_LT(std::abs(overlap - expected), overlap_tolerance);
            }
            for (int row = n; row < ld; ++row)
            {
                EXPECT_EQ(psi[row + band * ld], T(0));
            }
        }
    }
};
} // namespace

#endif
