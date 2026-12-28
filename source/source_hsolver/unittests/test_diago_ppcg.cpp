#include "test_ppcg_problem.h"
#include <gtest/gtest.h>
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#include <cstdlib>
#endif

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
        p.solve(solver);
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

TEST(DiagoPPCG, RejectsCollapsedRitzVectors)
{
    const double scale = 1.0 / std::sqrt(2.0);
    for (const double separation : {0.0, 1.0e-10, 1.0e-8, 1.0e-5})
    {
        SCOPED_TRACE(separation);
        for (const int budget : {0, 50})
        {
            SCOPED_TRACE(budget);
            Problem p(4, 2, 0);
            const T first(scale, scale);
            p.psi = {first, 0, 0, 0, first, separation, 0, 0};
            p.thresholds.assign(p.bands, 1.0e-8);
            Solver solver(1.0e-8, budget, 2, 1);
            p.solve(solver);

            // LAPACK may lose the second direction at the precision limit.
            // Every accepted pair must span the two lowest states.
            if (budget == 0)
            {
                EXPECT_EQ(solver.rayleigh_ritz_count(), 1);
            }
            if (budget > 0 && separation == 1.0e-5)
            {
                EXPECT_TRUE(solver.converged());
            }
            if (solver.converged())
            {
                EXPECT_GT(separation, 0.0);
                p.check(1.01e-8, 1.0e-12);
            }
            else
            {
                EXPECT_GT(solver.active_band_count(), 0);
            }
        }
    }
}

namespace ppcg_float_tests
{
using T = std::complex<float>;
using Real = float;

using ppcg_test::dense_h_multiply;

// Orthonormalize columns of psi in-place (S = I).
static void gram_schmidt(
    std::vector<T> &psi,
    int ld,
    int n_dim,
    int nband)
{
    for (int j = 0; j < nband; ++j)
    {
        for (int k = 0; k < j; ++k)
        {
            T dot = T(0.0f, 0.0f);
            for (int i = 0; i < n_dim; ++i)
            {
                dot += std::conj(psi[i + k * ld]) * psi[i + j * ld];
            }
            for (int i = 0; i < n_dim; ++i)
            {
                psi[i + j * ld] -= dot * psi[i + k * ld];
            }
        }
        Real nrm = 0.0f;
        for (int i = 0; i < n_dim; ++i)
        {
            nrm += std::norm(psi[i + j * ld]);
        }
        nrm = std::sqrt(nrm);
        for (int i = 0; i < n_dim; ++i)
        {
            psi[i + j * ld] /= nrm;
        }
    }
}

// -----------------------------------------------------------------------------
// Diagonal matrix: H = diag(1, 2, 3).  All eigenvalues are computed (nband ==
// n_dim), so there is no ambiguity about which end of the spectrum to converge
// to; single-precision Rayleigh-Ritz can otherwise drift toward the upper
// eigenvalues on some platforms.
// -----------------------------------------------------------------------------
TEST(DiagoPPCGFloatTest, DiagonalBlockSubspace)
{
    const int n_dim = 3;
    const int nband = 3;
    const int ld = n_dim;

    std::vector<T> H_mat(n_dim * n_dim, T(0.0f, 0.0f));
    for (int i = 0; i < n_dim; ++i)
    {
        H_mat[i + i * n_dim] = T(Real(i + 1), 0.0f);
    }

    std::vector<Real> prec(n_dim);
    for (int i = 0; i < n_dim; ++i)
    {
        prec[i] = Real(i + 1);
    }

    const Real exact[3] = {1.0f, 2.0f, 3.0f};
    std::vector<double> ethr(nband, 1e-4);

    std::mt19937 rng(42);
    std::uniform_real_distribution<Real> dist(-1.0f, 1.0f);
    std::vector<T> psi(ld * nband, T(0.0f, 0.0f));
    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i < n_dim; ++i)
        {
            psi[i + j * ld] = T(dist(rng), 0.0f);
        }
    }
    gram_schmidt(psi, ld, n_dim, nband);

    std::vector<T> psi_run = psi;
    std::vector<Real> eval(nband, 0.0f);

    hsolver::DiagoPPCG<T, hsolver::base_device::DEVICE_CPU> solver(
        /* diag_thr = */ 1e-5f,
        /* max_iter = */ 100,
        /* sbsize   = */ 3,
        /* rr_step  = */ 3);

    ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int ld_in, int ncol)
    { dense_h_multiply(H_mat.data(), n_dim, in, out, ld_in, ncol); };

    double avg_iter =
        ppcg_test::diagonalize(solver, h_op, nullptr, ld, nband, n_dim, psi_run.data(), eval.data(), ethr, prec.data());

    for (int i = 0; i < nband; ++i)
    {
        EXPECT_NEAR(double(eval[i]), double(exact[i]), 1e-4)
            << "Diagonal float BLOCK: eigenvalue[" << i << "] mismatch";
    }
    EXPECT_LE(avg_iter, 100.0) << "Diagonal float BLOCK: too many iterations";
}

// -----------------------------------------------------------------------------
// Tridiagonal Laplacian: H[i,i]=2, H[i,i±1]=-1, exact λ_k = 2 - 2cos(kπ/(n+1))
// -----------------------------------------------------------------------------
TEST(DiagoPPCGFloatTest, TridiagonalBlockSubspace)
{
    const Real pi = 3.14159265358979323846F;
    const int n_dim = 10;
    const int nband = 3;
    const int ld = n_dim;

    std::vector<T> H_mat(n_dim * n_dim, T(0.0f, 0.0f));
    for (int i = 0; i < n_dim; ++i)
    {
        H_mat[i + i * n_dim] = T(2.0f, 0.0f);
        if (i > 0)
        {
            H_mat[i + (i - 1) * n_dim] = T(-1.0f, 0.0f);
        }
        if (i < n_dim - 1)
        {
            H_mat[i + (i + 1) * n_dim] = T(-1.0f, 0.0f);
        }
    }

    std::vector<Real> prec(n_dim, 2.0f);
    std::vector<Real> exact(nband);
    for (int k = 0; k < nband; ++k)
    {
        exact[k] = 2.0f - 2.0f * std::cos(Real(k + 1) * pi / Real(n_dim + 1));
    }
    std::vector<double> ethr(nband, 1e-4);

    std::mt19937 rng(42);
    std::uniform_real_distribution<Real> dist(-1.0f, 1.0f);
    std::vector<T> psi(ld * nband, T(0.0f, 0.0f));
    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i < n_dim; ++i)
        {
            psi[i + j * ld] = T(dist(rng), 0.0f);
        }
    }
    gram_schmidt(psi, ld, n_dim, nband);

    std::vector<T> psi_run = psi;
    std::vector<Real> eval(nband, 0.0f);

    hsolver::DiagoPPCG<T, hsolver::base_device::DEVICE_CPU> solver(
        /* diag_thr = */ 1e-5f,
        /* max_iter = */ 100,
        /* sbsize   = */ 4,
        /* rr_step  = */ 4);

    ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int ld_in, int ncol)
    { dense_h_multiply(H_mat.data(), n_dim, in, out, ld_in, ncol); };

    double avg_iter =
        ppcg_test::diagonalize(solver, h_op, nullptr, ld, nband, n_dim, psi_run.data(), eval.data(), ethr, prec.data());

    for (int i = 0; i < nband; ++i)
    {
        EXPECT_NEAR(double(eval[i]), double(exact[i]), 1e-4)
            << "Tridiagonal float BLOCK: eigenvalue[" << i << "] mismatch";
    }
    EXPECT_LE(avg_iter, 100.0) << "Tridiagonal float BLOCK: too many iterations";
}

TEST(DiagoPPCGFloatTest, RestoresOrthonormalityOfFullRitzBasis)
{
    // The full-rank triangular input spans every eigenvector. In single
    // precision another Ritz solve can leave the norm error above 1e-6.
    const int n = 8;
    std::vector<T> psi(n * n, T(0));
    std::vector<T> h(n * n, T(0));
    for (int j = 0; j < n; ++j)
    {
        h[j + j * n] = Real(j + 1) / Real(n);
        for (int i = j; i < n; ++i)
        {
            psi[i + j * n] = 0.125f;
        }
        psi[j + j * n] += 1.0f;
    }
    const ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int ld, int count)
    { dense_h_multiply(h.data(), n, in, out, ld, count); };
    const std::vector<double> thresholds(n, 1.0e-4);
    const std::vector<Real> prec(n, 1.0f);
    std::vector<Real> values(n);
    hsolver::DiagoPPCG<T, CPU> solver(1.0e-4f, 2, n, 1);
    ppcg_test::diagonalize(solver, h_op, nullptr, n, n, n, psi.data(), values.data(), thresholds, prec.data());
    ASSERT_TRUE(solver.converged());
    for (int j = 0; j < n; ++j)
    {
        const Real expected = Real(j + 1) / Real(n);
        EXPECT_NEAR(values[j], expected, 1.0e-5);
        for (int k = 0; k < n; ++k)
        {
            std::complex<double> overlap(0);
            for (int i = 0; i < n; ++i)
            {
                const std::complex<double> left = psi[i + j * n];
                const std::complex<double> right = psi[i + k * n];
                overlap += std::conj(left) * right;
            }
            const double target = j == k ? 1.0 : 0.0;
            const double error = std::abs(overlap - target);
            EXPECT_LE(error, 1.0e-6);
        }
    }
}

TEST(DiagoPPCGFloatTest, RankDeficientStartupSubspace)
{
    const int n_dim = 4;
    const int nband = 2;
    const int ld = n_dim;
    const Real inv_sqrt_two = Real(1) / std::sqrt(Real(2));
    std::vector<T> h_mat(n_dim * n_dim, T(0));
    std::vector<Real> prec(n_dim);
    for (int i = 0; i < n_dim; ++i)
    {
        const Real value = Real(i + 1);
        h_mat[i + i * n_dim] = T(value, 0);
        prec[i] = value;
    }

    std::vector<T> psi(ld * nband, T(0));
    psi[0] = T(inv_sqrt_two, 0);
    psi[1] = T(inv_sqrt_two, 0);
    psi[3 + ld] = T(1, 0);
    std::vector<Real> eval(nband, Real(0));
    const std::vector<double> ethr(nband, 1e-4);
    const ppcg_test::CallbackHSOperator<T>::Function h_op = [&h_mat, n_dim](const T *in, T *out, int ld_in, int ncol)
    { dense_h_multiply(h_mat.data(), n_dim, in, out, ld_in, ncol); };
    hsolver::DiagoPPCG<T, hsolver::base_device::DEVICE_CPU> solver(
        /* diag_thr = */ 1e-5f,
        /* max_iter = */ 20,
        /* sbsize   = */ 1,
        /* rr_step  = */ 2);

    ppcg_test::diagonalize(solver, h_op, nullptr, ld, nband, n_dim, psi.data(), eval.data(), ethr, prec.data());

    EXPECT_NEAR(eval[0], Real(1), Real(2e-4));
    EXPECT_NEAR(eval[1], Real(2), Real(2e-4));
    EXPECT_TRUE(solver.converged());
}

} // namespace ppcg_float_tests

#ifdef __MPI
TEST(PPCGParallel, SolvesDistributedDiagonalProblem)
{
    const int rank_in_pool = ppcg_test::pool_domain().rank();
    const int nband = 3;
    const int n_local = 2 * nband; // each process owns this many rows

    // Each process owns a contiguous slice of the global diagonal.
    std::vector<Real> diag_local(n_local);
    std::vector<Real> prec(n_local);
    for (int i = 0; i < n_local; ++i)
    {
        diag_local[i] = Real(rank_in_pool * n_local + i + 1);
        prec[i] = diag_local[i];
    }

    std::vector<double> ethr(nband, 1e-8);

    // Random initial guess (fixed seed for reproducibility).
    std::mt19937 rng(42);
    std::uniform_real_distribution<Real> dist(-1.0, 1.0);
    std::vector<T> psi(n_local * nband, T(0.0, 0.0));
    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i < n_local; ++i)
        {
            psi[i + j * n_local] = T(dist(rng), 0.0);
        }
    }

    hsolver::DiagoPPCG<T, hsolver::base_device::DEVICE_CPU> solver(
        /* diag_thr = */ 1e-12,
        /* max_iter = */ 100,
        /* sbsize   = */ 2,
        /* rr_step  = */ nband);

    ppcg_test::CallbackHSOperator<T>::Function h_op = [&](const T *in, T *out, int ld, int ncol)
    {
        for (int j = 0; j < ncol; ++j)
        {
            for (int i = 0; i < n_local; ++i)
            {
                out[i + j * ld] = diag_local[i] * in[i + j * ld];
            }
        }
    };

    std::vector<Real> eval(nband, 0.0);
    ppcg_test::diagonalize(solver, h_op, nullptr, n_local, nband, n_local, psi.data(), eval.data(), ethr, prec.data());
    EXPECT_TRUE(solver.converged());
    EXPECT_EQ(solver.active_band_count(), 0);
    EXPECT_FALSE(solver.iteration_limit_reached());
    EXPECT_TRUE(std::isfinite(solver.max_residual()));
    EXPECT_LE(solver.max_residual(), 1.0e-8);
    for (int i = 0; i < nband; ++i)
    {
        EXPECT_NEAR(eval[i], Real(i + 1), 1e-6);
    }
}
#endif

int main(int argc, char **argv)
{
    testing::InitGoogleTest(&argc, argv);
#ifdef __MPI
    int nproc = 1;
    int myrank = 0;
    setupmpi(argc, argv, nproc, myrank);
    // Dense tests own a complete matrix per rank. Distributed runs pass the pool count.
    int kpar = nproc;
    if (argc > 1)
    {
        char *end = nullptr;
        const long pools = std::strtol(argv[1], &end, 10);
        if (end != argv[1] && *end == '\0' && pools > 0 && pools <= nproc)
        {
            kpar = static_cast<int>(pools);
        }
    }
    int nproc_in_pool = 1;
    int mypool = 0;
    int rank_in_pool = 0;
    divide_pools(nproc, myrank, nproc_in_pool, kpar, mypool, rank_in_pool);
    BP_WORLD = MPI_COMM_WORLD;
#endif
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    finishmpi();
#endif
    return result;
}
