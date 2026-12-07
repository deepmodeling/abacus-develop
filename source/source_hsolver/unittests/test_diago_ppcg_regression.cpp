#include "diago_ppcg_test_problem.h"
#include <gtest/gtest.h>

// Deterministic regressions for cached images and bounded refinement.
namespace hsolver
{
using ppcg_test::dense_h_multiply;

class DiagoPPCGProjectionTest : public ::testing::Test
{
  protected:
    void check_update_cancellation(const bool generalized)
    {
        const int dimension = 3;
        const int ld = 4;
        const int bands = 1;
        const int blocks = 3;
        const double perturbation = 1.0e-10;
        const std::vector<T> h = {T(1), T(0), T(0), T(0), T(3), T(0.3, -0.2), T(0), T(0.3, 0.2), T(10)};
        std::vector<T> s(dimension * dimension, T(0));
        s[0] = T(1);
        s[4] = T(1);
        s[8] = T(1);
        if (generalized)
        {
            s[4] = T(2);
            s[8] = T(3);
            s[5] = T(0.1, -0.05);
            s[7] = T(0.1, 0.05);
        }
        DiagoPPCG<T, base_device::DEVICE_CPU> solver(1.0e-12, 20, bands, 1);
        solver.ld_psi_ = ld;
        solver.n_dim_ = dimension;
        solver.n_band_ = bands;
        solver.hpsi_.assign(ld, T(0));
        solver.spsi_.assign(ld, T(0));
        solver.p_.assign(ld, T(0));
        solver.hp_.assign(ld, T(0));
        solver.sp_.assign(ld, T(0));
        DiagoPPCG<T, base_device::DEVICE_CPU>::SmallSubspace subspace;
        subspace.psi_l.assign(ld, T(0));
        subspace.w_l.assign(ld, T(0));
        subspace.p_l.assign(ld, T(0));
        subspace.psi_l[0] = T(1);
        subspace.w_l[1] = T(1);
        subspace.w_l[2] = T(perturbation);
        subspace.p_l[1] = T(1);
        const ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(h.data(), dimension, in, out, leading, count); };
        const ppcg_test::CallbackHSOperator<T>::Function s_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(s.data(), dimension, in, out, leading, count); };
        subspace.hpsi_l.assign(ld, T(0));
        subspace.spsi_l.assign(ld, T(0));
        subspace.hw_l.assign(ld, T(0));
        subspace.sw_l.assign(ld, T(0));
        subspace.hp_l.assign(ld, T(0));
        subspace.sp_l.assign(ld, T(0));
        h_op(subspace.psi_l.data(), subspace.hpsi_l.data(), ld, bands);
        s_op(subspace.psi_l.data(), subspace.spsi_l.data(), ld, bands);
        h_op(subspace.w_l.data(), subspace.hw_l.data(), ld, bands);
        s_op(subspace.w_l.data(), subspace.sw_l.data(), ld, bands);
        h_op(subspace.p_l.data(), subspace.hp_l.data(), ld, bands);
        s_op(subspace.p_l.data(), subspace.sp_l.data(), ld, bands);
        // W and P nearly cancel when forming the new direction. The result
        // is already transverse to X, so projection cancellation cannot detect it.
        subspace.k.assign(blocks * blocks, T(0));
        subspace.k[0] = T(1);
        subspace.k[1] = T(1);
        subspace.k[2] = T(-1);
        const std::vector<int> columns(1, 0);
        const ppcg_test::CallbackHSOperator<T> op(h_op, s_op);
        std::vector<T> x(ld, T(0));
        solver.update_one_block(op, x.data(), columns, bands, blocks, subspace);
        solver.project_search_directions(op, x.data(), columns, columns);
        std::vector<T> expected_h(ld, T(0));
        std::vector<T> expected_s(ld, T(0));
        h_op(solver.p_.data(), expected_h.data(), ld, bands);
        s_op(solver.p_.data(), expected_s.data(), ld, bands);
        double norm_squared = 0.0;
        double h_error_squared = 0.0;
        double s_error_squared = 0.0;
        for (int row = 0; row < dimension; ++row)
        {
            const T h_error = solver.hp_[row] - expected_h[row];
            const T s_error = solver.sp_[row] - expected_s[row];
            norm_squared += std::norm(solver.p_[row]);
            h_error_squared += std::norm(h_error);
            s_error_squared += std::norm(s_error);
        }
        ASSERT_GT(norm_squared, 0.0);
        const double relative_h_error_squared = h_error_squared / norm_squared;
        const double relative_s_error_squared = s_error_squared / norm_squared;
        const double relative_h_error = std::sqrt(relative_h_error_squared);
        const double relative_s_error = std::sqrt(relative_s_error_squared);
        EXPECT_LT(relative_h_error, 1.0e-12);
        EXPECT_LT(relative_s_error, 1.0e-12);
        EXPECT_EQ(solver.p_[dimension], T(0));
    }

    void check_projection_cancellation(const bool generalized)
    {
        SCOPED_TRACE(generalized);
        Problem p(2, 1, 1);
        p.h[3] = 1000.0;
        p.s[3] = generalized ? 3.1 : 1.0;
        const double overlap_norm = 1.0 + p.s[3].real();
        const double normalization = std::sqrt(overlap_norm);
        p.psi = {1.0 / normalization, 1.0 / normalization, T(0)};
        const std::vector<T> transverse = {p.s[3], T(-1), T(0)};
        Solver solver(1e-12, 1, 1, 1);
        solver.ld_psi_ = p.ld;
        solver.n_dim_ = p.n;
        solver.n_band_ = p.bands;
        solver.p_.assign(p.ld, T(0));
        solver.hp_.assign(p.ld, T(0));
        solver.sp_.assign(p.ld, T(0));
        solver.hpsi_.assign(p.ld, T(0));
        solver.spsi_.assign(p.ld, T(0));
        for (int row = 0; row < p.n; ++row)
        {
            solver.p_[row] = p.psi[row] + 1e-10 * transverse[row];
        }
        p.hpsi(p.psi.data(), solver.hpsi_.data(), p.ld, p.bands);
        p.spsi(p.psi.data(), solver.spsi_.data(), p.ld, p.bands);
        p.hpsi(solver.p_.data(), solver.hp_.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), solver.sp_.data(), p.ld, p.bands);
        const std::vector<int> columns(1, 0);
        solver.project_search_directions(p, p.psi.data(), columns, columns);
        std::vector<T> fresh_h(p.ld, T(0));
        std::vector<T> fresh_s(p.ld, T(0));
        p.hpsi(solver.p_.data(), fresh_h.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), fresh_s.data(), p.ld, p.bands);
        double direction_norm = 0.0;
        double h_error = 0.0;
        double s_error = 0.0;
        for (int row = 0; row < p.n; ++row)
        {
            const T h_difference = solver.hp_[row] - fresh_h[row];
            const T s_difference = solver.sp_[row] - fresh_s[row];
            direction_norm += std::norm(solver.p_[row]);
            h_error += std::norm(h_difference);
            s_error += std::norm(s_difference);
        }
        ASSERT_GT(direction_norm, 0.0);
        EXPECT_LT(direction_norm, 1e-18);
        const double relative_h_error_squared = h_error / direction_norm;
        const double relative_s_error_squared = s_error / direction_norm;
        const double relative_h_error = std::sqrt(relative_h_error_squared);
        const double relative_s_error = std::sqrt(relative_s_error_squared);
        EXPECT_LT(relative_h_error, 1e-12);
        EXPECT_LT(relative_s_error, 1e-12);
        EXPECT_EQ(solver.p_[p.n], T(0));
    }
};

TEST_F(DiagoPPCGProjectionTest, RefreshesImagesAfterDirectionCombinationCancellation)
{
    check_update_cancellation(false);
    check_update_cancellation(true);
}

TEST_F(DiagoPPCGProjectionTest, RefreshesImagesAfterNearParallelProjection)
{
    check_projection_cancellation(false);
    check_projection_cancellation(true);
}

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
        std::ostringstream log;
        p.solve(solver, log);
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
