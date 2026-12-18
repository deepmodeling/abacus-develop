#include "test_ppcg_problem.h"
#include <gtest/gtest.h>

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
        p.solve(solver);
        EXPECT_TRUE(solver.iteration_limit_reached());
        solves[index] = solver.rayleigh_ritz_count();
    }
    EXPECT_LT(solves[1], solves[0]);
}

TEST(DiagoPPCG, FailedRitzSolveKeepsAllBandsActive)
{
    Problem p(3, 2, 1);
    // A zero first column makes the overlap singular. Its residual is zero,
    // but there is no ordered Ritz basis from which to lock a prefix.
    std::fill(p.psi.begin(), p.psi.end(), T(0));
    p.psi[p.ld] = T(1);
    p.psi[p.ld + 1] = T(1);
    Solver solver(1e-12, 0, 2, 1);
    p.solve(solver);
    EXPECT_FALSE(solver.converged());
    EXPECT_EQ(solver.active_band_count(), p.bands);
    EXPECT_EQ(solver.first_active_band(), 0);
    EXPECT_DOUBLE_EQ(p.values[1], 1.5);
    const double expected_norm = std::sqrt(0.5);
    EXPECT_NEAR(solver.max_residual(), expected_norm, 1e-14);
}
