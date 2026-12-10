#include "diago_ppcg_test_problem.h"
#include <gtest/gtest.h>

struct MatrixCase
{
    bool overlap;
    bool repeated;
    int block;
    int ritz;
};
class DiagoPPCGMatrix : public ::testing::TestWithParam<MatrixCase>
{
};

TEST_P(DiagoPPCGMatrix, LowestEigenpairsResidualAndOrthogonality)
{
    const MatrixCase options = GetParam();
    Problem p(12, 4, 2);
    p.dense_spectrum(options.overlap, options.repeated);
    Solver solver(1e-12, 300, options.block, options.ritz);
    std::ostringstream log;
    p.solve(solver, log);
    ASSERT_TRUE(solver.converged());
    p.check(2e-10, 1e-10);
}

INSTANTIATE_TEST_SUITE_P(
    Analytical, DiagoPPCGMatrix,
    ::testing::Values(
        MatrixCase{false, false, 1, 1}, MatrixCase{false, true, 3, 4}, MatrixCase{true, false, 2, 1},
        MatrixCase{true, true, 3, 4}, MatrixCase{true, false, 10, 4}));

TEST(DiagoPPCG, HonorsRitzInterval)
{
    int solves[2] = {};
    for (int index = 0; index < 2; ++index)
    {
        Problem p(48, 8, 0);
        std::fill(p.h.begin(), p.h.end(), T(0));
        for (int row = 0; row < p.n; ++row)
        {
            p.h[row + row * p.n] = 2.0;
            if (row > 0)
            {
                p.h[row - 1 + row * p.n] = -1.0;
                p.h[row + (row - 1) * p.n] = -1.0;
            }
        }
        p.thresholds.assign(p.bands, 1e-14);
        const int interval = index == 0 ? 1 : 4;
        Solver solver(1e-14, 10, 2, interval);
        std::ostringstream log;
        p.solve(solver, log);
        EXPECT_TRUE(solver.iteration_limit_reached());
        solves[index] = solver.rayleigh_ritz_count();
    }
    EXPECT_LT(solves[1], solves[0]);
}

TEST(DiagoPPCG, LaterCorrectionsRecoverMultipleComplexGeneralizedRoots)
{
    for (int block : {1, 2, 3})
    {
        for (int ritz : {1, 4})
        {
            SCOPED_TRACE(block);
            SCOPED_TRACE(ritz);
            Problem p(6, 3, 0);
            p.exact = {1, 2, 3, 4, 5, 100};
            const std::vector<double> weights = {1, 2, 4, 7, 3, 5};
            p.rotate_spectrum(weights);
            std::fill(p.psi.begin(), p.psi.end(), T(0));
            p.thresholds.assign(p.bands, 1e-9);
            const double pi = std::acos(-1.0);
            for (int row = 0; row < p.n; ++row)
            {
                for (int k = 0; k < p.n; ++k)
                {
                    const double phase = 2.0 * pi * row * k / p.n;
                    const T vector = T(std::cos(phase), std::sin(phase)) / std::sqrt(p.n * weights[k]);
                    // Four components require recovery beyond the first [X,W] expansion;
                    // the other initial columns are exact, but undesired, high states.
                    if (k == 3 || k == 4)
                    {
                        p.psi[row + (k - 2) * p.ld] = vector;
                    }
                    else
                    {
                        p.psi[row] += 0.5 * vector;
                    }
                }
            }
            Solver solver(1e-9, 120, block, ritz);
            std::ostringstream log;
            p.solve(solver, log);
            EXPECT_TRUE(solver.converged());
            p.check(1e-9, 1e-11);
        }
    }
}

TEST(DiagoPPCG, ReportsUnconvergedAndInvalidFinalStates)
{
    for (int mode : {0, 1, 2})
    {
        SCOPED_TRACE(mode);
        Problem p(4, 2, 0);
        std::fill(p.psi.begin(), p.psi.end(), T(0));
        p.psi[0] = 1.0;
        p.psi[5] = p.psi[6] = 1.0 / std::sqrt(2.0);
        if (mode == 1)
        {
            // Exact starting pairs reach final certification without exhausting the budget.
            p.psi[5] = 1.0;
            p.psi[6] = 0.0;
            p.invalid_final = true;
        }
        if (mode == 2)
        {
            p.psi = {0, 0, 1, 0, 0, 0, 1, 0};
        }
        const int budget = mode == 1 ? 10 : 0;
        Solver solver(1e-12, budget, 2, 1);
        std::ostringstream log;
        p.solve(solver, log);
        EXPECT_FALSE(solver.converged());
        EXPECT_GT(solver.active_band_count(), 0);
        EXPECT_EQ(solver.iteration_limit_reached(), mode != 1);
        if (mode == 0)
        {
            EXPECT_EQ(solver.first_active_band(), 1);
        }
        if (mode == 1)
        {
            EXPECT_TRUE(std::isinf(solver.max_residual()));
        }
    }
}

TEST(DiagoPPCG, RejectsInvalidBuffersAndOversizedWorkspaces)
{
    Problem p(4, 2, 0);
    Solver solver(1e-12, 1, 1, 1);
    std::ostringstream log;
    const hsolver::PPCGTraceContext context = {0, 0};
    EXPECT_THROW(
        solver.diag(p, p.ld, p.bands, p.n, nullptr, p.values.data(), p.thresholds, p.prec.data(), log, context),
        std::invalid_argument);
    p.thresholds[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(p.solve(solver, log), std::invalid_argument);
    p.thresholds[0] = 1e-10;
    p.prec[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(p.solve(solver, log), std::invalid_argument);
    const int maximum = std::numeric_limits<int>::max();
    const int shapes[][2] = {{maximum / 2 + 1, 2}, {maximum / 3 + 1, 2}, {1, 32768}, {1, 20000}, {1, 12000}};
    const std::vector<double> empty_thresholds;
    for (const int (&shape)[2] : shapes)
    {
        try
        {
            solver.diag(
                p, shape[0], shape[1], 1, p.psi.data(), p.values.data(), empty_thresholds, p.prec.data(), log, context);
            FAIL() << "Oversized workspace accepted";
        }
        catch (const std::invalid_argument &error)
        {
            EXPECT_STREQ(error.what(), "PPCG: workspace dimensions exceed integer indexing or LAPACK limits.");
        }
    }
    EXPECT_EQ(p.h_calls, 0);
}

TEST(DiagoPPCG, RefinesOccupiedBandsWithUnequalThresholds)
{
    for (double overlap : {1.0, 2.0})
    {
        for (double tail_error : {1e-14, 1e-10})
        {
            Problem p(4, 2, 0);
            std::fill(p.psi.begin(), p.psi.end(), T(0));
            const double scale = 1.0 / std::sqrt(overlap);
            p.psi[0] = p.psi[5] = scale;
            p.psi[2] = 1e-14 * scale;
            p.psi[7] = tail_error * scale;
            for (T &value : p.h)
            {
                value *= overlap;
            }
            for (T &value : p.s)
            {
                value *= overlap;
            }
            p.thresholds = {1e-14, tail_error > 1e-14 ? 1e-8 : 1e-14};
            Solver solver(1e-14, 1, 2, 1);
            std::ostringstream log;
            p.solve(solver, log);
            EXPECT_TRUE(solver.converged());
            EXPECT_FALSE(solver.iteration_limit_reached());
            for (int band = 0; band < p.bands; ++band)
            {
                double residual = 0;
                for (int row = 0; row < p.n; ++row)
                {
                    const T r = overlap * (double(row + 1) - p.values[band]) * p.psi[row + band * p.ld];
                    residual += std::norm(r);
                }
                EXPECT_LT(std::sqrt(residual), p.thresholds[band]);
                EXPECT_NEAR(p.values[band], double(band + 1), 1e-14);
            }
            p.check(1e-8, 1e-14);
        }
    }
}

#include "../kernels/ppcg_kernel_op.h"
#include "../ppcg_workspace.h"

#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <limits>

namespace
{
using ResidualDevice = base_device::DEVICE_CPU;

template <typename Real>
void check_residual_cancellation()
{
    using T = std::complex<Real>;
    using Workspace = typename hsolver::PPCGWorkspaceType<T, ResidualDevice>::type;
    using Values = typename hsolver::PPCGWorkspaceType<Real, ResidualDevice>::type;
    const int exponent = -(std::numeric_limits<Real>::digits / 2 + 1);
    const Real delta = std::ldexp(Real(1), exponent);
    const Real eigenvalue = Real(1) + delta;
    const Real imaginary_h = Real(1) + Real(2) * delta;
    const Real real_s = Real(1) - delta;
    const Real imaginary_s = Real(1) + delta;
    const T h[2] = {T(1, imaginary_h), T(0)};
    const T s[2] = {T(real_s, imaginary_s), T(0)};
    const T padding(123, -45);
    Workspace hx(2, T(0));
    Workspace sx(2, T(0));
    Workspace residual(2, T(0));
    const T initial[2] = {padding, padding};
    Values values(1, Real(0));
    base_device::memory::synchronize_memory_op<T, ResidualDevice, base_device::DEVICE_CPU>()(hx.data(), h, 2);
    base_device::memory::synchronize_memory_op<T, ResidualDevice, base_device::DEVICE_CPU>()(sx.data(), s, 2);
    base_device::memory::synchronize_memory_op<T, ResidualDevice, base_device::DEVICE_CPU>()(
        residual.data(), initial, 2);
    base_device::memory::synchronize_memory_op<Real, ResidualDevice, base_device::DEVICE_CPU>()(
        values.data(), &eigenvalue, 1);
    hsolver::PPCGVectorOps<T, ResidualDevice>::residual(1, 2, 1, hx.data(), sx.data(), values.data(), residual.data());
    T result[2];
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, ResidualDevice>()(
        result, residual.data(), 2);
    // The exact residual is (+delta^2, -delta^2). Rounding the product
    // before subtraction would incorrectly report zero in both components.
    const Real square = delta * delta;
    EXPECT_EQ(result[0], T(square, -square));
    EXPECT_EQ(result[1], padding);
}

TEST(PPCGResidualKernel, PreservesDoublePrecisionCancellationRemainder) { check_residual_cancellation<double>(); }

TEST(PPCGResidualKernel, PreservesFloatPrecisionCancellationRemainder) { check_residual_cancellation<float>(); }
} // namespace

#include <gtest/gtest.h>
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#endif

int main(int argc, char **argv)
{
#ifdef __MPI
    int nproc = 1;
    int myrank = 0;
    setupmpi(argc, argv, nproc, myrank);
    int nproc_in_pool = 1;
    int kpar = nproc;
    int mypool = 0;
    int rank_in_pool = 0;
    divide_pools(nproc, myrank, nproc_in_pool, kpar, mypool, rank_in_pool);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    finishmpi();
#endif
    return result;
}
