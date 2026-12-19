#include "source_hsolver/unittests/test_diago_lcao_fixture.h"

#include <cmath>
#include <sstream>

/************************************************
 *  unit test of LCAO diagonalization
 ***********************************************/

/**
 * Tested function:
 *  - hsolver::DiagoElpa::diag (for ELPA)
 *  - hsolver::DiagoScalapack::diag (for Scalapack)
 *
 * The 2d block cyclic distribution of H/S matrix is done by
 * self-realized functions in source_hsolver/unittests/diago_elpa_utils.h
 */

class DiagoGammaOnlyTest : public ::testing::TestWithParam<DiagoPrepare<double>>
{
};

TEST_P(DiagoGammaOnlyTest, LCAO)
{
    std::stringstream out_info;
    DiagoPrepare<double> dp = GetParam();
    ASSERT_TRUE(dp.produce_HS());

    // Skip lapack tests in multi-process environment
    // LAPACK is a serial solver and cannot work with distributed matrices
    if (dp.ks_solver == "lapack" && dp.dsize > 1)
    {
        GTEST_SKIP() << "Skipping lapack test with " << dp.dsize
                     << " MPI processes (lapack only supports single process)";
    }

    dp.diago();

    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        bool pass = dp.compare_eigen(out_info);
        EXPECT_TRUE(pass) << out_info.str();
    }

    MPI_Barrier(MPI_COMM_WORLD);
}

INSTANTIATE_TEST_SUITE_P(
    DiagoTest,
    DiagoGammaOnlyTest,
    ::testing::Values( // int nlocal, int nbands, int nb2d, int sparsity, std::string ks_solver_in, std::string hfname,
                       // std::string sfname DiagoPrepare<double>(0, 0, 1, 0, "genelpa", "H-GammaOnly-Si2.dat",
                       // "S-GammaOnly-Si2.dat")
#ifdef __ELPA
        DiagoPrepare<double>(0, 0, 32, 0, "genelpa", "H-GammaOnly-Si64.dat", "S-GammaOnly-Si64.dat"),
#endif
        DiagoPrepare<double>(0, 0, 1, 0, "scalapack_gvx", "H-GammaOnly-Si2.dat", "S-GammaOnly-Si2.dat"),
        // DiagoPrepare<double>(0, 0, 32, 0, "scalapack_gvx", "H-GammaOnly-Si64.dat", "S-GammaOnly-Si64.dat"),
        DiagoPrepare<double>(0, 0, 1, 0, "lapack", "H-GammaOnly-Si2.dat", "S-GammaOnly-Si2.dat")
        // DiagoPrepare<double>(0, 0, 32, 0, "lapack", "H-GammaOnly-Si64.dat", "S-GammaOnly-Si64.dat")
    ));

class DiagoKPointsTest : public ::testing::TestWithParam<DiagoPrepare<std::complex<double>>>
{
};
TEST_P(DiagoKPointsTest, LCAO)
{
    std::stringstream out_info;
    DiagoPrepare<std::complex<double>> dp = GetParam();
    ASSERT_TRUE(dp.produce_HS());

    // Skip lapack tests in multi-process environment
    // LAPACK is a serial solver and cannot work with distributed matrices
    if (dp.ks_solver == "lapack" && dp.dsize > 1)
    {
        GTEST_SKIP() << "Skipping lapack test with " << dp.dsize
                     << " MPI processes (lapack only supports single process)";
    }

    dp.diago();

    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        bool pass = dp.compare_eigen(out_info);
        EXPECT_TRUE(pass) << out_info.str();
    }
    MPI_Barrier(MPI_COMM_WORLD);
}
INSTANTIATE_TEST_SUITE_P(
    DiagoTest,
    DiagoKPointsTest,
    ::testing::Values( // int nlocal, int nbands, int nb2d, int sparsity, std::string ks_solver_in, std::string hfname,
                       // std::string sfname DiagoPrepare<std::complex<double>>(800, 400, 32, 7, "genelpa", "", ""),
#ifdef __ELPA
        DiagoPrepare<std::complex<double>>(0, 0, 1, 0, "genelpa", "H-KPoints-Si2.dat", "S-KPoints-Si2.dat"),
#endif
        // DiagoPrepare<std::complex<double>>(0, 0, 32, 0, "genelpa", "H-KPoints-Si64.dat", "S-KPoints-Si64.dat"),
        DiagoPrepare<std::complex<double>>(0, 0, 1, 0, "lapack", "H-KPoints-Si2.dat", "S-KPoints-Si2.dat"),
        DiagoPrepare<std::complex<double>>(0, 0, 1, 0, "scalapack_gvx", "H-KPoints-Si2.dat", "S-KPoints-Si2.dat"),
        DiagoPrepare<std::complex<double>>(0, 0, 32, 0, "scalapack_gvx", "H-KPoints-Si64.dat", "S-KPoints-Si64.dat")));

/// Replace the symmetric matrix A (size x size) by P A P with P = I - 2 v v^T / (v^T v).
void reflect_both_sides(std::vector<double>& matrix, const std::vector<double>& direction, const int size)
{
    double norm_squared = 0.0;
    for (int i = 0; i < size; ++i)
    {
        norm_squared += direction[i] * direction[i];
    }
    std::vector<double> product(size, 0.0);
    for (int i = 0; i < size; ++i)
    {
        for (int j = 0; j < size; ++j)
        {
            product[i] += matrix[i * size + j] * direction[j];
        }
    }
    double projection = 0.0;
    for (int i = 0; i < size; ++i)
    {
        projection += direction[i] * product[i];
    }
    const double scale = 2.0 / norm_squared;
    const double outer_scale = 4.0 * projection / (norm_squared * norm_squared);
    for (int i = 0; i < size; ++i)
    {
        for (int j = 0; j < size; ++j)
        {
            matrix[i * size + j] += -scale * (direction[i] * product[j] + product[i] * direction[j])
                                    + outer_scale * direction[i] * direction[j];
        }
    }
}

/// Fill dp with H = Q D Q^T and S = I on every rank. D holds `cluster_size` eigenvalues 1e-5 apart from
/// index `cluster_begin` on, far closer than the p?stein clustering tolerance (ORFAC = 1e-3 times the norm
/// of the tridiagonal matrix), and eigenvalues 0.1 apart elsewhere. Q is a product of nlocal Householder
/// reflections, so that H is dense while its eigenvalues stay known.
template <class T> void produce_clustered_HS(DiagoPrepare<T>& dp, const int cluster_begin, const int cluster_size)
{
    const int size = dp.nlocal;
    const int matrix_size = size * size;
    std::vector<double> dense(matrix_size, 0.0);
    for (int i = 0; i < size; ++i)
    {
        const bool in_cluster = (i >= cluster_begin) && (i < cluster_begin + cluster_size);
        const double cluster_level = 0.1 * cluster_begin + 1.0e-5 * (i - cluster_begin);
        const double level = in_cluster ? cluster_level : 0.1 * i;
        dense[i * size + i] = level;
    }
    for (int reflection = 0; reflection < size; ++reflection)
    {
        std::vector<double> direction(size, 0.0);
        for (int i = 0; i < size; ++i)
        {
            const double phase = 0.7 * (reflection + 1.0) * (i + 1.0) + 0.3 * reflection;
            direction[i] = std::sin(phase);
        }
        reflect_both_sides(dense, direction, size);
    }
    const T zero(0.0);
    dp.h.assign(matrix_size, zero);
    dp.s.assign(matrix_size, zero);
    for (int i = 0; i < matrix_size; ++i)
    {
        dp.h[i] = T(dense[i]);
    }
    for (int i = 0; i < size; ++i)
    {
        dp.s[i * size + i] = T(1.0);
    }
    dp.e_solver.resize(size, 0.0);
    dp.e_lapack.resize(size, 1.0);
}

/// 180 close eigenvalues among the 200 requested bands of a 400 x 400 problem. On a
/// process grid of 2 x 2 or larger, the eigenvector workspace that p?sygvx reports in
/// its query, plus the default reorthogonalization room of DiagoScalapack
/// (degeneracy_max = 12), holds fewer vectors per process than the cluster, so p?sygvx
/// returns info = 2 and the solver must retry with more workspace. With 1 to 3
/// processes the query already leaves room for the cluster, and the test passes
/// without a retry.
template <class T> void check_clustered_eigenvalues(const std::string& label)
{
    std::stringstream out_info;
    DiagoPrepare<T> dp(400, 200, 1, 0, "scalapack_gvx", label, "identity");
    produce_clustered_HS(dp, 10, 180);
    EXPECT_NO_THROW(dp.diago());
    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        const bool pass = dp.compare_eigen(out_info);
        EXPECT_TRUE(pass) << out_info.str();
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

TEST(DiagoScalapackClusterTest, GammaOnlyRetriesWithMoreWorkspace)
{
    check_clustered_eigenvalues<double>("clustered-real");
}

TEST(DiagoScalapackClusterTest, KPointsRetriesWithMoreWorkspace)
{
    check_clustered_eigenvalues<std::complex<double>>("clustered-complex");
}

#ifdef __ELPA
class DiagoElpaNativeUpperTest : public ::testing::TestWithParam<int>
{
};

TEST_P(DiagoElpaNativeUpperTest, PreservesInputsAndIgnoresLowerTriangle)
{
    DiagoPrepare<std::complex<double>> dp(
        0,
        0,
        GetParam(),
        0,
        "genelpa",
        "H-KPoints-Si2.dat",
        "S-KPoints-Si2.dat");
    ASSERT_TRUE(dp.produce_HS());
    dp.diago_native_with_poisoned_lower();
    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        std::stringstream out_info;
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}

INSTANTIATE_TEST_SUITE_P(BlockSizes, DiagoElpaNativeUpperTest, ::testing::Values(1, 2, 3));

TEST(DiagoElpaComplexTest, UsesAuthoritativeUpperTriangle)
{
    std::stringstream out_info;
    DiagoPrepare<std::complex<double>> dp(
        0,
        0,
        1,
        0,
        "genelpa",
        "H-KPoints-Si2.dat",
        "S-KPoints-Si2.dat");
    ASSERT_TRUE(dp.produce_HS());

    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        for (int row = 1; row < dp.nlocal; ++row)
        {
            for (int col = 0; col < row; ++col)
            {
                dp.h[row * dp.nlocal + col] = std::complex<double>(17.0 + row + col, -13.0);
            }
        }
    }

    dp.diago();
    if (dp.myrank == 0)
    {
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}

TEST(DiagoElpaComplexTest, FallbackUsesAuthoritativeUpperTriangle)
{
    std::stringstream out_info;
    DiagoPrepare<std::complex<double>> dp(
        0,
        0,
        1,
        0,
        "genelpa",
        "H-KPoints-Si2.dat",
        "S-KPoints-Si2.dat");
    ASSERT_TRUE(dp.produce_HS());

    // Supply a precomputed, non-diagonal S^{-1/2} to exercise
    // DecomposedState == 3 directly, without relying on Cholesky failure.
    if (dp.myrank == 0)
    {
        std::vector<std::complex<double>> inverse_sqrt(dp.s.size(), 0.0);
        std::fill(dp.s.begin(), dp.s.end(), 0.0);
        for (int i = 0; i < dp.nlocal; ++i)
        {
            inverse_sqrt[i * dp.nlocal + i] = 1.0;
            dp.s[i * dp.nlocal + i] = 1.0;
        }
        const double off_diagonal = 0.25;
        const double denominator = 1.0 - off_diagonal * off_diagonal;
        inverse_sqrt[1] = off_diagonal;
        inverse_sqrt[dp.nlocal] = off_diagonal;
        // For the leading 2-by-2 block B = S^{-1/2}, S = B^{-2}.
        dp.s[0] = (1.0 + off_diagonal * off_diagonal) / (denominator * denominator);
        dp.s[1] = -2.0 * off_diagonal / (denominator * denominator);
        dp.s[dp.nlocal] = dp.s[1];
        dp.s[dp.nlocal + 1] = dp.s[0];
        dp.diago_lapack();
        for (int row = 1; row < dp.nlocal; ++row)
        {
            for (int col = 0; col < row; ++col)
            {
                dp.h[row * dp.nlocal + col] = std::complex<double>(17.0 + row + col, -13.0);
            }
        }
        dp.s = inverse_sqrt;
    }

    dp.pb2d();
    dp.distribute_data();
    int decomposed_state = 3;
    ELPA_Solver solver(
        false,
        MPI_COMM_WORLD,
        dp.nbands,
        dp.hmtest.nrow,
        dp.hmtest.ncol,
        dp.hmtest.desc);
    solver.generalized_eigenvector(
        dp.h_local.data(),
        dp.s_local.data(),
        decomposed_state,
        dp.e_solver.data(),
        dp.psi.get_pointer());
    solver.exit();

    EXPECT_EQ(decomposed_state, 3);
    if (dp.myrank == 0)
    {
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}
#endif

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int mypnum, dsize;
    MPI_Comm_size(MPI_COMM_WORLD, &dsize);
    MPI_Comm_rank(MPI_COMM_WORLD, &mypnum);

    testing::InitGoogleTest(&argc, argv);
    ::testing::TestEventListeners &listeners = ::testing::UnitTest::GetInstance()->listeners();
    if (mypnum != 0)
    {
        delete listeners.Release(listeners.default_result_printer());
    }
    int result = RUN_ALL_TESTS();

    if (mypnum == 0 && result != 0)
    {
        std::cout << "ERROR:some tests are not passed" << std::endl;
        return result;
    }
    MPI_Finalize();
    return 0;
}
