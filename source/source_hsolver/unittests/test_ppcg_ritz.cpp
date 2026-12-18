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
