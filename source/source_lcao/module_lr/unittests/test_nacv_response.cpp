/** @file test_nacv_response.cpp
 * @brief Exercise spin-resolved gap ordering and polarized Z-vector solves.
 */
#include "../nacv_response.h"
#include "../nacv_solver.h"
#include "source_base/parallel_blkcyc.h"
#include <algorithm>
#include <functional>
#include <gtest/gtest.h>
#include <vector>

TEST(NacvResponse, UnequalSpinWindowsKeepOccupiedMajorOrder)
{
    std::vector<Parallel_Blkcyclic> layouts(2);
    layouts[0].set_serial(2, 2);
    layouts[1].set_serial(3, 1);
    const std::vector<int> nocc{2, 1};
    const double energies[] = {-3, -1, 2, 4, -2, 1, 6, 7};
    std::vector<double> gaps(7);
    LR::prepare_nac_diagonal(layouts, energies, nocc, 4, 1, 2, gaps);
    const std::vector<double> expected{5, 7, 3, 5, 3, 8, 9};
    EXPECT_EQ(gaps, expected);
}

TEST(NacvResponse, SingleSolveMatchesPolarizedHalfDifference)
{
    const std::vector<double> matrix{3.0, 1.0, 1.0, 2.0};
    LR::NacvFactorization factors(matrix, 2);
    int solved_rows = 0;
    const std::function<void(double *, double *, int)> solve =
        [&factors, &solved_rows](double *rhs, double *solution, int rows)
    {
        std::vector<double> columns(rhs, rhs + 2 * rows);
        factors.solve(columns, rows);
        std::copy(columns.begin(), columns.end(), solution);
        solved_rows += rows;
    };
    double rhs[] = {5.0, -1.0, 2.0, 4.0};
    double diagnostic[4]{};
    double single[4]{};
    LR::solve_polarized_rhs(rhs, diagnostic, 2, true, solve);
    EXPECT_EQ(solved_rows, 2);
    LR::solve_polarized_rhs(rhs, single, 2, false, solve);
    EXPECT_EQ(solved_rows, 3);
    for (int i = 0; i < 2; ++i)
    {
        EXPECT_NEAR(single[i], 0.5 * (diagnostic[i] - diagnostic[i + 2]), 1e-14);
        EXPECT_DOUBLE_EQ(single[i + 2], -single[i]);
    }
}
