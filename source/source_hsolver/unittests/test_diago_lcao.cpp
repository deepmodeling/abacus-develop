#include "diago_prepare.h"
#include "mpi.h"
#include "source_base/matrix_block.h"
#include "source_hsolver/diago_lapack.h"
#include "source_hsolver/diago_scalapack.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"
#include "source_base/parallel_common.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#ifdef __ELPA
#include "source_hsolver/diago_elpa.h"
#include "source_hsolver/module_genelpa/elpa_solver.h"
#endif
#include "source_base/module_external/scalapack_connector.h"

#define PRINT_HS false
#define REPEATRUN 1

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

template <typename T>
DiagoPrepare<T>::DiagoPrepare(
    int nlocal,
    int nbands,
    int nb2d,
    int sparsity,
    std::string ks_solver,
    std::string hfname,
    std::string sfname)
    : nlocal(nlocal), nbands(nbands), nb2d(nb2d), sparsity(sparsity), ks_solver(ks_solver), hfname(hfname),
      sfname(sfname)
{
    dsize = Parallel_Common::comm_size(MPI_COMM_WORLD);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);

    bool supported = ks_solver == "scalapack_gvx" || ks_solver == "lapack";
#ifdef __ELPA
    supported = supported || ks_solver == "genelpa";
#endif
    if (!supported)
    {
        if (myrank == 0)
        {
            std::cout << "ERROR: undefined ks_solver: " << ks_solver << std::endl;
        }
        exit(1);
    }
}

template <typename T>
bool DiagoPrepare<T>::read_HS()
{
    bool readhfile = false;
    bool readsfile = false;
    if (this->myrank == 0)
    {
        int hdim;
        int sdim;
        readhfile = LCAO_DIAGO_TEST::read_hs<std::vector<T>>(hfname, this->h);
        readsfile = LCAO_DIAGO_TEST::read_hs<std::vector<T>>(sfname, this->s);
        hdim = sqrt(this->h.size());
        sdim = sqrt(this->s.size());
        if (hdim != sdim)
        {
            printf("Error: dimensions of H and S are not equal, %d, %d\n", hdim, sdim);
            readhfile = readsfile = false;
        }
        nlocal = hdim;
    }
    Parallel_Common::bcast_int(nlocal);
    Parallel_Common::bcast_bool(readhfile);
    Parallel_Common::bcast_bool(readsfile);
    nbands = nlocal / 2;
    return readhfile && readsfile;
}

template <typename T>
void DiagoPrepare<T>::print_hs()
{
    if (!PRINT_HS)
    {
        return;
    }
    if (myrank == 0)
    {
        std::ofstream fp("hmatrix.dat");
        LCAO_DIAGO_TEST::print_matrix(
            fp,
            this->h.data(),
            nlocal,
            nlocal,
            true);
        fp.close();
        fp.open("smatrix.dat");
        LCAO_DIAGO_TEST::print_matrix(
            fp,
            this->s.data(),
            nlocal,
            nlocal,
            true);
        fp.close();
    }
}

template <typename T>
void DiagoPrepare<T>::pb2d()
{
    int nprows;
    int npcols;
    int myprow;
    int mypcol;
    LCAO_DIAGO_TEST::process_2d(
        nprows,
        npcols,
        myprow,
        mypcol,
        icontxt);

    hmtest.nrow = LCAO_DIAGO_TEST::na_rc(
        nlocal,
        nb2d,
        nprows,
        myprow); // the number of row of the new_matrix in each process
    hmtest.ncol = LCAO_DIAGO_TEST::na_rc(
        nlocal,
        nb2d,
        npcols,
        mypcol); // the number of column of the new_matrix in each process
    int ISRC = 0;
    int info;
    ScalapackConnector::descinit(
        hmtest.desc,
        nlocal,
        nlocal,
        nb2d,
        nb2d,
        ISRC,
        ISRC,
        icontxt,
        hmtest.nrow,
        info);
    if (info != 0)
    {
        printf("Invalid blacs-distribution. Abort!\n");
        exit(1);
    }
}

template <typename T>
void DiagoPrepare<T>::distribute_data()
{

    int local_size = hmtest.nrow * hmtest.ncol;
    this->h_local.resize(local_size);
    this->s_local.resize(local_size);

    LCAO_DIAGO_TEST::distribute_data<T>(
        this->h.data(),
        this->h_local.data(),
        nlocal,
        nb2d,
        hmtest.nrow,
        hmtest.ncol,
        icontxt);
    LCAO_DIAGO_TEST::distribute_data<T>(
        this->s.data(),
        this->s_local.data(),
        nlocal,
        nb2d,
        hmtest.nrow,
        hmtest.ncol,
        icontxt);
    psi.resize(1, hmtest.ncol, hmtest.nrow);
}

template <typename T>
void DiagoPrepare<T>::diago()
{
    this->pb2d();
    this->distribute_data();
    this->print_hs();

    double starttime = 0.0;
    double endtime = 0.0;
    MPI_Barrier(MPI_COMM_WORLD);
    starttime = MPI_Wtime();
    for (int i = 0; i < REPEATRUN; i++)
    {
        hmtest.h_local = this->h_local;
        hmtest.s_local = this->s_local;
        ModuleBase::MatrixBlock<T> h_mat;
        ModuleBase::MatrixBlock<T> s_mat;
        hmtest.matrix(h_mat, s_mat);
        if (ks_solver == "scalapack_gvx")
        {
            hsolver::DiagoScalapack<T> dh(nlocal, nbands);
            dh.diag(
                h_mat,
                s_mat,
                psi,
                e_solver.data());
        }
        else if (ks_solver == "lapack")
        {
            hsolver::DiagoLapack<T> la(nlocal, nbands);
            la.diag(
                h_mat,
                s_mat,
                psi,
                e_solver.data());
        }
#ifdef __ELPA
        else if (ks_solver == "genelpa")
        {
            hsolver::DiagoElpa<T> dh(nlocal, nbands);
            dh.diag(
                h_mat,
                s_mat,
                psi,
                e_solver.data());
        }
#endif
        // dh.diag(&hmtest, psi, e_solver.data());
    }
    endtime = MPI_Wtime();
    hsolver_time = (endtime - starttime) / REPEATRUN;
    // delete dh;
}

template <typename T>
void DiagoPrepare<T>::diago_lapack()
{
    double starttime = 0.0;
    double endtime = 0.0;
    starttime = MPI_Wtime();
    for (int i = 0; i < REPEATRUN; i++)
    {
        LCAO_DIAGO_TEST::lapack_diago(
            this->h.data(),
            this->s.data(),
            this->e_lapack.data(),
            nlocal);
    }
    endtime = MPI_Wtime();
    lapack_time = (endtime - starttime) / REPEATRUN;
}

template class DiagoPrepare<double>;
template class DiagoPrepare<std::complex<double>>;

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
    int mypnum;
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
