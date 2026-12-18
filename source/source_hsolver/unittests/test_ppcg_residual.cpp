#include "test_ppcg_problem.h"
#include <gtest/gtest.h>

namespace hsolver
{
class DiagoPPCGRefinementTest : public ::testing::Test
{
  protected:
    void check_refinement(
        const bool generalized,
        const bool exact,
        const int invalid_application,
        const double requested_threshold,
        const int band_hint)
    {
        using ppcg_test::T;
        const int dimension = 4;
        const int leading_dimension = 6;
        const int bands = 2;
        const int size = leading_dimension * bands;
        const std::vector<double> spectrum = {0.5, 2.0, 5.0, 8.0};
        std::vector<T> h(dimension * dimension, T(0));
        std::vector<T> s(dimension * dimension, T(0));
        std::vector<double> overlap(dimension, 1.0);
        for (int row = 0; row < dimension; ++row)
        {
            if (generalized)
            {
                overlap[row] = 0.5 + row;
            }
            h[row + row * dimension] = spectrum[row] * overlap[row];
            s[row + row * dimension] = overlap[row];
        }
        std::vector<T> vectors(size, T(0));
        vectors[0] = 1.0 / std::sqrt(overlap[0]);
        const double contamination = exact ? 0.0 : 0.1;
        vectors[leading_dimension + 1] = std::sqrt(1.0 - contamination * contamination) / std::sqrt(overlap[1]);
        vectors[leading_dimension + 2] = T(0, contamination / std::sqrt(overlap[2]));
        int applications_until_failure = 0;
        const ppcg_test::CallbackHSOperator<T>::Function hop = [&](const T *input, T *output, int ld, int count)
        {
            if (applications_until_failure > 0 && --applications_until_failure == 0)
            {
                const double invalid = std::numeric_limits<double>::quiet_NaN();
                std::fill(output, output + ld * count, T(invalid));
                return;
            }
            ppcg_test::dense_h_multiply(h.data(), dimension, input, output, ld, count);
        };
        const ppcg_test::CallbackHSOperator<T>::Function sop = [&](const T *input, T *output, int ld, int count)
        { ppcg_test::dense_h_multiply(s.data(), dimension, input, output, ld, count); };
        const ppcg_test::CallbackHSOperator<T> op(hop, sop);
        const std::vector<double> thresholds(bands, requested_threshold);
        const std::vector<double> preconditioner(dimension, 1.0);
        std::vector<double> values(bands);
        DiagoPPCG<T, base_device::DEVICE_CPU> solver(1e-14, 0, 2, 1);
        ppcg_test::diagonalize(
            solver, hop, sop, leading_dimension, bands, dimension, vectors.data(), values.data(), thresholds,
            preconditioner.data());
        const std::vector<T> original = vectors;
        const std::vector<double> original_values = values;
        const double original_residual = solver.max_residual();
        const std::vector<int> columns = {0, 1};
        applications_until_failure = invalid_application;
        const bool accepted =
            solver.refine_stalled_residual(op, vectors.data(), values.data(), thresholds, columns, band_hint);
        const bool expected_acceptance = !exact && invalid_application == 0;
        EXPECT_EQ(accepted, expected_acceptance);
        if (!expected_acceptance)
        {
            EXPECT_EQ(vectors, original);
            EXPECT_EQ(values, original_values);
        }
        for (int row = 0; row < leading_dimension; ++row)
        {
            EXPECT_EQ(vectors[row], original[row]);
        }
        double maximum_residual = 0.0;
        for (int band = 0; band < bands; ++band)
        {
            double residual_squared = 0.0;
            for (int row = 0; row < dimension; ++row)
            {
                const T x = vectors[row + band * leading_dimension];
                const T residual = (spectrum[row] - values[band]) * overlap[row] * x;
                residual_squared += std::norm(residual);
            }
            const double residual_norm = std::sqrt(residual_squared);
            maximum_residual = std::max(maximum_residual, residual_norm);
            for (int other = 0; other < bands; ++other)
            {
                T inner_product(0);
                for (int row = 0; row < dimension; ++row)
                {
                    inner_product += std::conj(vectors[row + band * leading_dimension]) * overlap[row] *
                                     vectors[row + other * leading_dimension];
                }
                const T expected = band == other ? T(1) : T(0);
                const double error = std::abs(inner_product - expected);
                EXPECT_LT(error, 2e-14);
            }
            for (int row = dimension; row < leading_dimension; ++row)
            {
                EXPECT_EQ(vectors[row + band * leading_dimension], T(0));
            }
        }
        if (accepted)
        {
            EXPECT_LT(maximum_residual, original_residual);
            EXPECT_LE(values[1], original_values[1]);
            EXPECT_GE(values[1], spectrum[1]);
        }
    }

    void check_eigenvalue_only_refinement(const bool generalized)
    {
        SCOPED_TRACE(generalized);
        Problem p(4, 2, 2);
        std::fill(p.psi.begin(), p.psi.end(), T(0));
        const double weight = generalized ? 4.0 : 1.0;
        p.s[5] = weight;
        p.h[5] = 2.0 * weight;
        p.psi[0] = 1.0;
        p.psi[p.ld + 1] = 1.0 / std::sqrt(weight);
        p.thresholds.assign(p.bands, 1e-18);
        Solver solver(1e-18, 0, 2, 1);
        p.solve(solver);
        const std::vector<T> original_vectors = p.psi;
        const double neighboring_value = p.values[0];
        p.values[1] = p.exact[1];
        const double infinity = std::numeric_limits<double>::infinity();
        for (int ulp = 0; ulp < 4; ++ulp)
        {
            p.values[1] = std::nextafter(p.values[1], infinity);
        }
        const double perturbed_value = p.values[1];
        solver.compute_eigenpair_residual(p.values.data());
        const std::vector<int> columns = {0, 1};
        const bool accepted =
            solver.refine_stalled_residual(p, p.psi.data(), p.values.data(), p.thresholds, columns, 1);
        EXPECT_TRUE(accepted);
        EXPECT_EQ(p.psi, original_vectors);
        EXPECT_EQ(p.values[0], neighboring_value);
        EXPECT_LT(p.values[1], perturbed_value);
        EXPECT_EQ(p.values[1], p.exact[1]);
        p.check(1e-16, 1e-14);
    }
};

TEST_F(DiagoPPCGRefinementTest, CorrectsFourUlpEigenvalueErrorWithoutMovingExactState)
{
    check_eigenvalue_only_refinement(false);
    check_eigenvalue_only_refinement(true);
}

TEST_F(DiagoPPCGRefinementTest, PreservesGeometryAndConvergedNeighbors)
{
    check_refinement(false, false, 0, 1e-14, -1);
    check_refinement(true, false, 0, 1e-14, -1);
    check_refinement(true, true, 0, 1e-14, -1);
    check_refinement(true, false, 0, 0.5, 1);
}

TEST_F(DiagoPPCGRefinementTest, RestoresStateAfterNonfiniteApplications)
{
    for (const int application : {1, 2, 3})
    {
        SCOPED_TRACE(application);
        check_refinement(true, false, application, 1e-14, -1);
    }
}
} // namespace hsolver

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
            p.solve(solver);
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
