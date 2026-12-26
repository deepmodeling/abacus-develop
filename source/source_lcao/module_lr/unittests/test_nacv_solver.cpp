/** @file test_nacv_solver.cpp
 * @brief Check convergence and residuals for CG and preconditioned CG responses.
 */
#include "../nacv_solver.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <cstdint>
#include <functional>
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

namespace
{
bool owns_rhs() { return ModuleBase::world_comm_domain().rank() == 0; }

void diagonal_operator(const double *input, double *output)
{
    output[0] = 2.0 * input[0];
    output[1] = 5.0 * input[1];
}
} // namespace

TEST(ZeqCgPrecision, RequestedThresholdChangesSmallResponseResolution)
{
    double rhs[] = {1e-7, -2e-7};
    double loose[] = {7.0, 7.0};
    double tight[] = {7.0, 7.0};
    LR::solve_nac_cg(loose, rhs, 2, 1, diagonal_operator, false, 1e-6, 10);
    LR::solve_nac_cg(tight, rhs, 2, 1, diagonal_operator, false, 1e-12, 10);
    EXPECT_DOUBLE_EQ(loose[0], 0.0);
    EXPECT_DOUBLE_EQ(loose[1], 0.0);
    EXPECT_NEAR(tight[0], rhs[0] / 2.0, 1e-14);
    EXPECT_NEAR(tight[1], rhs[1] / 5.0, 1e-14);

    // The scaled RHS is below 1e-8, but the physical RHS is still above it.
    const double gaps[] = {1e4, 1e6};
    double z_vec[] = {0.0, 0.0};
    LR::solve_nac_cg(z_vec, rhs, gaps, 2, 1, diagonal_operator, false, 1e-8, 10);
    EXPECT_NEAR(z_vec[0], rhs[0] / 2.0, 1e-14);
    EXPECT_NEAR(z_vec[1], rhs[1] / 5.0, 1e-14);
}

/** @brief Require bounded update progress when valid norm reductions round differently. */
TEST(ZeqCgPrecision, ResidualReplacementMakesProgressAtTheThreshold)
{
    const int size = 32;
    for (std::uint32_t seed = 1; seed <= 64; ++seed)
    {
        std::vector<double> rhs(size, 0.0);
        std::uint32_t state = seed;
        for (int index = 0; index < size; ++index)
        {
            state = 1664525u * state + 1013904223u;
            const double mantissa = 1.0 + static_cast<double>(state & 65535u) / 65536.0;
            const int exponent = static_cast<int>((state >> 16) % 24) - 12;
            rhs[index] = std::ldexp(mantissa, exponent);
        }
        double scalar_squared = 0.0;
        for (int index = 0; index < size; ++index)
        {
            scalar_squared += rhs[index] * rhs[index];
        }
        double *const rhs_data = rhs.data();
        const double blas_squared = BlasConnector::dot(size, rhs_data, 1, rhs_data, 1);
        const double scalar_norm = std::sqrt(scalar_squared);
        const double blas_norm = std::sqrt(blas_squared);
        if (!(blas_norm < scalar_norm))
        {
            continue;
        }
        std::vector<double> solution(size, 0.0);
        double *const solution_data = solution.data();
        int operator_calls = 0;
        const std::function<void(const double *, double *)> identity = [&](const double *input, double *output)
        {
            ++operator_calls;
            if (operator_calls > 4)
            {
                // Bound a regression rather than letting the unit test hang.
                throw std::runtime_error("A residual replacement repeated without a CG update");
            }
            for (int index = 0; index < size; ++index)
            {
                output[index] = input[index];
            }
        };
        const bool test_force = false;
        const int maximum_updates = 1;
        const int states = 1;
        EXPECT_NO_THROW(
            LR::solve_nac_cg(
                solution_data, rhs_data, size, states, identity, test_force, scalar_norm, maximum_updates));
        EXPECT_LE(operator_calls, 4);
        return;
    }
    GTEST_SKIP() << "This BLAS/compiler did not produce a residual-norm rounding boundary";
}

TEST(ZeqCgPrecision, IterationLimitRejectsAnUncertifiedVector)
{
    double rhs[] = {1.0, -3.0};
    double solution[] = {0.0, 0.0};
    EXPECT_THROW(LR::solve_nac_cg(solution, rhs, 2, 1, diagonal_operator, false, 1e-12, 1), std::runtime_error);
}

TEST(ZeqCgPrecision, CertifiesTheActualOperatorAtTheReturnedVector)
{
    double rhs[] = {1.0};
    double solution[] = {0.0};
    const std::function<void(const double *, double *)> nonlinear = [](const double *input, double *output)
    {
        const double scale = std::abs(input[0]) > .75 ? 2.0 : 1.0;
        output[0] = scale * input[0];
    };
    EXPECT_THROW(LR::solve_nac_cg(solution, rhs, 1, 1, nonlinear, false, 1e-10, 10), std::runtime_error);
}

TEST(ZeqCgPrecision, CertifiesZeroAndNonzeroRhsOnlyOnce)
{
    double rhs[] = {1.0};
    double solution[] = {9.0};
    int applications = 0;
    const std::function<void(const double *, double *)> diagonal = [&applications](const double *input, double *output)
    {
        ++applications;
        output[0] = 2.0 * input[0];
    };
    LR::solve_nac_cg(solution, rhs, 1, 1, diagonal, false, 1e-12, 4);
    EXPECT_EQ(applications, 2);
    EXPECT_DOUBLE_EQ(solution[0], 0.5);

    rhs[0] = 0.0;
    applications = 0;
    LR::solve_nac_cg(solution, rhs, 1, 1, diagonal, false, 1e-12, 4);
    EXPECT_EQ(applications, 1);
    EXPECT_DOUBLE_EQ(solution[0], 0.0);
}

TEST(ZeqCgMpi, CoupledRhsWithEmptyRanks)
{
    const int local_size = owns_rhs() ? 3 : 0;
    const int states = 2;
    const int local_rhs_size = local_size * states;
    std::vector<double> rhs(local_rhs_size, 0.0);
    std::vector<double> expected;
    if (owns_rhs())
    {
        // The same positive-definite Hessian acts on both state-major RHS rows.
        // L = {{4,1,0},{1,3,1},{0,1,2}}.
        rhs = {2.0, -2.0, 4.0, -3.5, 2.5, 4.5};
        expected = {1.0, -2.0, 3.0, -1.0, 0.5, 2.0};
    }
    const std::vector<double> original_rhs = rhs;
    const std::size_t rhs_size = rhs.size();
    std::vector<double> solution(rhs_size, 7.0);
    const std::function<void(const double *, double *)> hessian = [local_size, states](
                                                                      const double *input, double *output)
    {
        if (local_size == 0)
        {
            return;
        }
        for (int state = 0; state < states; ++state)
        {
            const int offset = state * local_size;
            output[offset] = 4.0 * input[offset] + input[offset + 1];
            output[offset + 1] = input[offset] + 3.0 * input[offset + 1] + input[offset + 2];
            output[offset + 2] = input[offset + 1] + 2.0 * input[offset + 2];
        }
    };
    double *const solution_data = solution.data();
    double *const rhs_data = rhs.data();
    LR::solve_nac_cg(solution_data, rhs_data, local_size, states, hessian, false, 1e-12, 10);
    EXPECT_EQ(rhs, original_rhs);
    for (std::size_t index = 0; index < expected.size(); ++index)
    {
        EXPECT_NEAR(solution[index], expected[index], 1e-12);
    }
    std::vector<double> applied(rhs_size, 0.0);
    double *const applied_data = applied.data();
    hessian(solution_data, applied_data);
    double residual_squared = 0.0;
    for (std::size_t index = 0; index < rhs.size(); ++index)
    {
        const double residual = applied[index] - rhs[index];
        residual_squared += residual * residual;
    }
    Parallel_Reduce::reduce_all(residual_squared);
    EXPECT_LT(std::sqrt(residual_squared), 1e-12);
}

TEST(ZeqCgMpi, PreconditioningReducesWorkOnIllConditionedSystem)
{
    // Two ranks span seven decades of the orbital spectrum.
    const int n = 4;
    const int states = 2;
    const double scale = owns_rhs() ? 1.0 : 1e4;
    const double diag[n] = {scale, 10 * scale, 100 * scale, 1000 * scale};
    int cg_calls = 0;
    int pcg_calls = 0;
    const std::function<void(const double *, double *)> apply_cg = [&](const double *in, double *out)
    {
        ++cg_calls;
        for (int i = 0; i < n * states; ++i)
        {
            out[i] = diag[i % n] * in[i];
        }
    };
    const std::function<void(const double *, double *)> apply_pcg = [&](const double *in, double *out)
    {
        ++pcg_calls;
        for (int i = 0; i < n; ++i)
        {
            out[i] = diag[i] * in[i];
        }
    };
    const std::vector<double> original{1, 2, 3, 4, 5, -6, 7, -8};
    std::vector<double> rhs = original;
    double cg[n * states] = {};
    double pcg[n * states] = {};
    const double tol = 1e-12;
    double *const rhs_data = rhs.data();
    LR::solve_nac_cg(cg, rhs_data, n, states, apply_cg, false, tol, 400);
    EXPECT_EQ(rhs, original);
    LR::solve_nac_cg(pcg, rhs_data, diag, n, states, apply_pcg, false, tol, 400);
    EXPECT_EQ(rhs, original);
    EXPECT_LT(pcg_calls, cg_calls * states);
    for (const double *z : {cg, pcg})
    {
        double norm2 = 0.0;
        for (int i = 0; i < n * states; ++i)
        {
            EXPECT_NEAR(z[i], original[i] / diag[i % n], tol);
            const double residual = diag[i % n] * z[i] - original[i];
            norm2 += residual * residual;
        }
        Parallel_Reduce::reduce_all(norm2);
        EXPECT_LT(std::sqrt(norm2), tol);
    }
}

TEST(ZeqCgPrecision, PcgHandlesIndefiniteHessian)
{
    const int local_size = 4;
    std::vector<double> eigenvalues = {-0.05, 0.25, 2.5, 40.0};
    std::vector<double> diag = {0.05, 0.25, 2.5, 40.0};
    std::vector<double> rhs{0.1, -0.3, 0.7, -1.2};
    const std::function<void(const double *, double *)> apply = [&eigenvalues, local_size](
                                                                    const double *in, double *out)
    {
        for (int i = 0; i < local_size; ++i)
        {
            out[i] = eigenvalues[i] * in[i];
        }
    };
    std::vector<double> solution(local_size, 0.0);
    const double tol = 1e-12;
    const int max_iter = 20;
    const bool test_force = false;
    LR::solve_nac_cg(solution.data(), rhs.data(), diag.data(), local_size, 1, apply, test_force, tol, max_iter);
    for (int i = 0; i < local_size; ++i)
    {
        EXPECT_NEAR(solution[i], rhs[i] / eigenvalues[i], 1e-11);
    }
}
