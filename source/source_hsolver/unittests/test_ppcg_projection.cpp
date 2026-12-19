#include "test_ppcg_problem.h"
#include <gtest/gtest.h>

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
        const int basis_size = ld * blocks;
        subspace.basis.assign(basis_size, T(0));
        subspace.basis[0] = T(1);
        subspace.basis[ld + 1] = T(1);
        subspace.basis[ld + 2] = T(perturbation);
        subspace.basis[2 * ld + 1] = T(1);
        const ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(h.data(), dimension, in, out, leading, count); };
        const ppcg_test::CallbackHSOperator<T>::Function s_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(s.data(), dimension, in, out, leading, count); };
        subspace.hbasis.assign(basis_size, T(0));
        subspace.sbasis.assign(basis_size, T(0));
        h_op(subspace.basis.data(), subspace.hbasis.data(), ld, blocks);
        s_op(subspace.basis.data(), subspace.sbasis.data(), ld, blocks);
        // W and P nearly cancel when forming the new direction. The result
        // is already transverse to X, so projection cancellation cannot detect it.
        subspace.k.assign(blocks * blocks, T(0));
        subspace.k[0] = T(1);
        subspace.k[1] = T(1);
        subspace.k[2] = T(-1);
        const ppcg_test::CallbackHSOperator<T> op(h_op, s_op);
        std::vector<T> x(ld, T(0));
        solver.update_one_block(op, x.data(), 0, bands, blocks, subspace);
        solver.project_search_directions(op, x.data(), 0);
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
        solver.project_search_directions(p, p.psi.data(), 0);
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
    void check_partial_refresh()
    {
        Problem p(8, 4, 1);
        std::fill(p.psi.begin(), p.psi.end(), T(0));
        for (int j = 0; j < p.bands; ++j)
        {
            p.psi[j + j * p.ld] = T(1);
        }
        Solver solver(1e-12, 0, 2, 1);
        p.solve(solver);
        ASSERT_TRUE(solver.converged());

        // Band 0 is locked. Projection cancels most of bands 1 and 3, while
        // the direction for band 2 already lies outside the retained states.
        solver.p_[0] = T(1);
        solver.p_[p.ld + 1] = T(1);
        solver.p_[p.ld + 5] = T(1e-10);
        solver.p_[2 * p.ld + 6] = T(1);
        solver.p_[3 * p.ld + 3] = T(1);
        solver.p_[3 * p.ld + 7] = T(0, 2e-10);
        p.hpsi(solver.p_.data(), solver.hp_.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), solver.sp_.data(), p.ld, p.bands);
        // These two stale entries must be replaced by a single H/S batch.
        solver.hp_[p.ld + 5] = T(0);
        solver.sp_[3 * p.ld + 7] = T(0);
        const int expected_calls = p.h_calls + 1;
        solver.project_search_directions(p, p.psi.data(), 1);
        EXPECT_EQ(p.h_calls, expected_calls);
        EXPECT_EQ(solver.p_[0], T(1));
        EXPECT_EQ(solver.p_[2 * p.ld + 6], T(1));
        EXPECT_EQ(solver.p_[p.ld + 5], T(1e-10));
        EXPECT_EQ(solver.p_[3 * p.ld + 7], T(0, 2e-10));
        std::vector<T> expected_h(p.psi.size(), T(0));
        std::vector<T> expected_s(p.psi.size(), T(0));
        p.hpsi(solver.p_.data(), expected_h.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), expected_s.data(), p.ld, p.bands);
        EXPECT_EQ(solver.hp_, expected_h);
        EXPECT_EQ(solver.sp_, expected_s);
    }
};

TEST_F(DiagoPPCGProjectionTest, RefreshesOnlySeparatedActiveDirections) { check_partial_refresh(); }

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

} // namespace hsolver
