#include "test_ppcg_problem.h"
#include <gtest/gtest.h>

TEST(DiagoPPCG, RejectsInvalidBuffersAndOversizedWorkspaces)
{
    Problem p(4, 2, 0);
    Solver solver(1e-12, 1, 1, 1);
    EXPECT_THROW(
        solver.diag(p, p.ld, p.bands, p.n, nullptr, p.values.data(), p.thresholds, p.prec.data()),
        std::invalid_argument);
    p.thresholds[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(p.solve(solver), std::invalid_argument);
    p.thresholds[0] = 1e-10;
    p.prec[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(p.solve(solver), std::invalid_argument);
    const int maximum = std::numeric_limits<int>::max();
    const int shapes[][2] = {{maximum / 2 + 1, 2}, {maximum / 3 + 1, 2}, {1, 32768}, {1, 20000}, {1, 12000}};
    const std::vector<double> empty_thresholds;
    for (const int (&shape)[2] : shapes)
    {
        try
        {
            solver.diag(p, shape[0], shape[1], 1, p.psi.data(), p.values.data(), empty_thresholds, p.prec.data());
            FAIL() << "Oversized workspace accepted";
        }
        catch (const std::invalid_argument &error)
        {
            EXPECT_STREQ(error.what(), "PPCG: workspace dimensions exceed integer indexing or LAPACK limits.");
        }
    }
    EXPECT_EQ(p.h_calls, 0);
}

namespace ppcg_float_tests
{
using T = std::complex<float>;
using Real = float;
using ppcg_test::dense_h_multiply;

// -----------------------------------------------------------------------------
// Non-finite input validation (throws).
// -----------------------------------------------------------------------------
TEST(DiagoPPCGFloatTest, NonFiniteInputThrows)
{
    const int n_dim = 5;
    const int nband = 3;
    const int ld = n_dim;

    std::vector<T> H_mat(n_dim * n_dim, T(0.0f, 0.0f));
    for (int i = 0; i < n_dim; ++i)
    {
        H_mat[i + i * n_dim] = T(Real(i + 1), 0.0f);
    }

    std::vector<Real> prec(n_dim, 1.0f);
    std::vector<T> psi(ld * nband, T(1.0f, 0.0f));
    std::vector<Real> eval(nband, 0.0f);
    std::vector<double> ethr(nband, 1e-4);

    hsolver::DiagoPPCG<T, hsolver::base_device::DEVICE_CPU> solver(
        /* diag_thr = */ 1e-5f, 100, 3, 3);

    ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int ld_in, int ncol)
    { dense_h_multiply(H_mat.data(), n_dim, in, out, ld_in, ncol); };

    std::vector<double> bad_ethr = ethr;
    bad_ethr[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(
        ppcg_test::diagonalize(solver, h_op, nullptr, ld, nband, n_dim, psi.data(), eval.data(), bad_ethr, prec.data()),
        std::invalid_argument);

    std::vector<Real> bad_prec = prec;
    bad_prec[0] = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_THROW(
        ppcg_test::diagonalize(solver, h_op, nullptr, ld, nband, n_dim, psi.data(), eval.data(), ethr, bad_prec.data()),
        std::invalid_argument);
}
} // namespace ppcg_float_tests

#ifdef __MPI
TEST(PPCGParallel, RejectsInvalidInputBeforeAnyOperatorCall)
{
    const int rank_in_pool = ppcg_test::pool_domain().rank();
    Problem p(6, 3, 0);
    Solver solver(1e-12, 100, 2, 3);

    // One invalid rank must stop every rank in its pool before H/S collectives.
    if (rank_in_pool == 0)
    {
        p.prec[0] = std::numeric_limits<double>::quiet_NaN();
    }
    EXPECT_THROW(p.solve(solver), std::invalid_argument);
    EXPECT_EQ(p.h_calls, 0);

    // The wavefunction fits in an int, but the local [X,W,P] workspace does not.
    p.prec[0] = 1.0;
    if (rank_in_pool == 0)
    {
        p.ld = std::numeric_limits<int>::max() / p.bands;
    }
    EXPECT_THROW(p.solve(solver), std::invalid_argument);
    EXPECT_EQ(p.h_calls, 0);
}
#endif
