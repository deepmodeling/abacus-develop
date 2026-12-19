#include "source_hsolver/unittests/test_diago_lcao_fixture.h"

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
