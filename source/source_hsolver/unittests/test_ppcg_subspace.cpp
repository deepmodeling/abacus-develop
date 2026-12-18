#include "test_ppcg_problem.h"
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
    p.solve(solver);
    ASSERT_TRUE(solver.converged());
    p.check(2e-10, 1e-10);
}

INSTANTIATE_TEST_SUITE_P(
    Analytical, DiagoPPCGMatrix,
    ::testing::Values(
        MatrixCase{false, false, 1, 1}, MatrixCase{false, true, 3, 4}, MatrixCase{true, false, 2, 1},
        MatrixCase{true, true, 3, 4}, MatrixCase{true, false, 10, 4}));

TEST(DiagoPPCG, StartupWithOneActiveColumnAndPaddedStates)
{
    // The locked prefix leaves rectangular cross blocks in the startup Gram matrices.
    Problem p(4, 3, 2);
    std::fill(p.psi.begin(), p.psi.end(), T(0));
    p.psi[0] = T(1);
    p.psi[p.ld + 1] = T(1);
    p.psi[2 * p.ld + 2] = T(1);
    p.psi[2 * p.ld + 3] = T(0, 1);
    Solver solver(1e-12, 1, 2, 1);
    p.solve(solver);
    ASSERT_TRUE(solver.converged());
    p.check(1e-12, 1e-12);
}
