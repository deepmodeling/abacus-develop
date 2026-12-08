#include "mpi.h"
#include "source_base/matrix_block.h"
#include "source_hsolver/diago_lapack.h"
#include "source_hsolver/diago_scalapack.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"
#include "string.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#ifdef __ELPA
#include "source_hsolver/diago_elpa.h"
#include "source_hsolver/diago_elpa_native.h"
#include "source_hsolver/module_genelpa/elpa_solver.h"
#ifdef __ROCM
#include "source_base/module_device/device.h"
#include <elpa/elpa_version.h>
#if ELPA_API_VERSION >= 20221101
#include <elpa/elpa_configured_options.h>
#endif

#include <cstdlib>
#include <cstring>
#endif
#endif
#include "source_base/module_external/scalapack_connector.h"

// Observe the actual solve handle through test-target-only linker wrappers.
#if defined(__ELPA) && defined(__ROCM) && defined(__linux__)
namespace
{
bool observe_elpa_gpu = false;
int elpa_gpu_option_calls = 0;
int elpa_gpu_device_calls = 0;
int elpa_gpu_setup_calls = 0;
} // namespace

extern "C" void __real_elpa_set_integer(elpa_t handle, const char* name, int value, int* error);

extern "C" void __wrap_elpa_set_integer(elpa_t handle, const char* name, int value, int* error)
{
    __real_elpa_set_integer(handle, name, value, error);
    if (observe_elpa_gpu)
    {
        const bool gpu_option = std::strcmp(name, "amd-gpu") == 0;
        const bool gpu_device = std::strcmp(name, "use_gpu_id") == 0;
        if (gpu_option || gpu_device)
        {
            EXPECT_EQ(*error, ELPA_OK) << "ELPA rejected " << name;
        }
        if (gpu_option)
        {
            ++elpa_gpu_option_calls;
            EXPECT_EQ(value, 1);
        }
        if (gpu_device)
        {
            ++elpa_gpu_device_calls;
            const int device_id = base_device::DeviceContext::instance().get_device_id();
            EXPECT_EQ(value, device_id);
        }
    }
}

#if ELPA_WITH_NVIDIA_GPU_VERSION || (ELPA_WITH_AMD_GPU_VERSION && ELPA_API_VERSION >= 20241103)
extern "C" int __real_elpa_setup_gpu(elpa_t handle);

extern "C" int __wrap_elpa_setup_gpu(elpa_t handle)
{
    if (observe_elpa_gpu)
    {
        ++elpa_gpu_setup_calls;
        int gpu_enabled = 0;
        int gpu_error = ELPA_OK;
        elpa_get_integer(handle, "amd-gpu", &gpu_enabled, &gpu_error);
        EXPECT_EQ(gpu_error, ELPA_OK) << "ELPA GPU option readback failed";
        EXPECT_EQ(gpu_enabled, 1) << "ELPA AMD GPU acceleration is disabled";
        int selected_device = -1;
        int device_error = ELPA_OK;
        elpa_get_integer(handle, "use_gpu_id", &selected_device, &device_error);
        const int device_id = base_device::DeviceContext::instance().get_device_id();
        EXPECT_EQ(device_error, ELPA_OK) << "ELPA GPU device readback failed";
        EXPECT_EQ(selected_device, device_id) << "ELPA GPU device differs from the ABACUS assignment";
    }
    const int status = __real_elpa_setup_gpu(handle);
    if (observe_elpa_gpu)
    {
        EXPECT_EQ(status, ELPA_OK) << "ELPA GPU setup failed";
    }
    return status;
}
#endif
#endif

#define PASSTHRESHOLD 1e-10
#define DETAILINFO false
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

/// Minimal H(k)/S(k) supplier. The LCAO eigensolvers take the matrix blocks
/// directly, so this test no longer needs a hamilt::Hamilt subclass.
template <typename T> class HamiltTEST
{
  public:
    int desc[9];
    int nrow, ncol;
    std::vector<T> h_local;
    std::vector<T> s_local;

    void matrix(ModuleBase::MatrixBlock<T> &hk_in, ModuleBase::MatrixBlock<T> &sk_in)
    {
        hk_in = ModuleBase::MatrixBlock<T>{this->h_local.data(), (size_t)this->nrow, (size_t)this->ncol,
            this->desc};
        sk_in = ModuleBase::MatrixBlock<T>{this->s_local.data(), (size_t)this->nrow, (size_t)this->ncol,
            this->desc};
    }
};

template <class T> class DiagoPrepare
{
  public:
    DiagoPrepare(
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
        MPI_Comm_size(MPI_COMM_WORLD, &dsize);
        MPI_Comm_rank(MPI_COMM_WORLD, &myrank);

        if (ks_solver == "scalapack_gvx")
            ;
        //             dh = new hsolver::DiagoScalapack<T>;
        else if (ks_solver == "lapack")
            ;
#ifdef __ELPA
        else if (ks_solver == "genelpa")
            ;
//             dh = new hsolver::DiagoElpa<T>;
#endif
        else
        {
            if (myrank == 0)
            {
                std::cout << "ERROR: undefined ks_solver: " << ks_solver << std::endl;
            }
            exit(1);
        }
    }

    int dsize, myrank;
    int nlocal, nbands, nb2d, sparsity;
    double hsolver_time = 0.0, lapack_time = 0.0;
    std::string ks_solver, sfname, hfname;
    HamiltTEST<T> hmtest;
    std::vector<T> h;
    std::vector<T> s;
    std::vector<T> h_local;
    std::vector<T> s_local;
    psi::Psi<T> psi;
    std::vector<double> e_solver;
    std::vector<double> e_lapack;
    std::vector<double> abc;
    int icontxt;

    bool read_HS()
    {
        bool readhfile = false;
        bool readsfile = false;
        if (this->myrank == 0)
        {
            int hdim, sdim;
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
        MPI_Bcast(
            &nlocal,
            1,
            MPI_INT,
            0,
            MPI_COMM_WORLD);
        MPI_Bcast(
            &readhfile,
            1,
            MPI_C_BOOL,
            0,
            MPI_COMM_WORLD);
        MPI_Bcast(
            &readsfile,
            1,
            MPI_C_BOOL,
            0,
            MPI_COMM_WORLD);
        nbands = nlocal / 2;
        if (readhfile && readsfile)
        {
            return true;
        }
        return false;
    }

    bool produce_HS()
    {
        bool ok = this->read_HS();

        e_solver.resize(nlocal, 0.0);
        e_lapack.resize(nlocal, 1.0);

        return ok;
    }

#ifdef __ELPA
    void diago_native_with_poisoned_lower(const bool use_gpu)
    {
        this->pb2d();
        this->distribute_data();
        int nprows;
        int npcols;
        int myprow;
        int mypcol;
        BlacsConnector::gridinfo(
            icontxt,
            nprows,
            npcols,
            myprow,
            mypcol);
        for (int col = 0; col < hmtest.ncol; ++col)
        {
            const int global_col = (col / nb2d * npcols + mypcol) * nb2d + col % nb2d;
            for (int row = 0; row < hmtest.nrow; ++row)
            {
                const int global_row = (row / nb2d * nprows + myprow) * nb2d + row % nb2d;
                if (global_row > global_col)
                {
                    const int index = row + col * hmtest.nrow;
                    h_local[index] = T(123.0 + global_row + global_col);
                    s_local[index] = T(0.0);
                }
            }
        }
        hmtest.h_local = h_local;
        hmtest.s_local = s_local;
        ModuleBase::MatrixBlock<T> h_mat;
        ModuleBase::MatrixBlock<T> s_mat;
        hmtest.matrix(h_mat, s_mat);
        hsolver::DiagoElpaNative<T> solver(nlocal, nbands, use_gpu);
        solver.diag(
            h_mat,
            s_mat,
            psi,
            e_solver.data());
        EXPECT_EQ(hmtest.h_local, h_local);
        EXPECT_EQ(hmtest.s_local, s_local);
        // A second solve must not reuse an in-place decomposition of the
        // private overlap copy or alter the caller's matrix storage.
        solver.diag(
            h_mat,
            s_mat,
            psi,
            e_solver.data());
        EXPECT_EQ(hmtest.h_local, h_local);
        EXPECT_EQ(hmtest.s_local, s_local);
    }
#endif

    void print_hs()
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

    void pb2d()
    {
        int nprows, npcols, myprow, mypcol;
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
        int ISRC = 0, info;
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

    void distribute_data()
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

    void set_env() {}

    void diago()
    {
        this->pb2d();
        this->distribute_data();
        this->print_hs();
        this->set_env();

        double starttime = 0.0, endtime = 0.0;
        MPI_Barrier(MPI_COMM_WORLD);
        starttime = MPI_Wtime();
        for (int i = 0; i < REPEATRUN; i++)
        {
            hmtest.h_local = this->h_local;
            hmtest.s_local = this->s_local;
            ModuleBase::MatrixBlock<T> h_mat, s_mat;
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

    void diago_lapack()
    {
        double starttime = 0.0, endtime = 0.0;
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

    bool compare_eigen(std::stringstream &out_info)
    {
        double maxerror = 0.0;
        int iindex = 0;
        bool pass = true;
        for (int i = 0; i < nbands; i++)
        {
            // EXPECT_NEAR(e_lapack[i], e_solver[i], PASSTHRESHOLD);
            double error = std::abs(e_lapack[i] - e_solver[i]);
            if (!std::isfinite(error))
            {
                out_info << "Non-finite eigenvalue difference at index " << i;
                return false;
            }
            if (error > maxerror)
            {
                maxerror = error;
                iindex = i;
            }
            if (error > PASSTHRESHOLD)
            {
                pass = false;
            }
        }

        std::cout << "H/S matrix are read from " << hfname << ", " << sfname << std::endl;
        std::cout << "solver=" << ks_solver << ", NLOCAL=" << nlocal << ", nbands=" << nbands << ", nb2d=" << nb2d;
        std::cout << std::endl;
        out_info << "solver time: " << hsolver_time << "s, LAPACK time(1 core):" << lapack_time << "s" << std::endl;
        out_info << "Maximum difference between ks_hsolver and LAPACK is " << maxerror << " (" << iindex
                 << "-th eigenvalue), the pass threshold is " << PASSTHRESHOLD << std::endl;

        if (DETAILINFO)
        {
            std::cout << out_info.str();
            out_info.str("");
            out_info.clear();
        }
        return pass;
    }
};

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
    dp.diago_native_with_poisoned_lower(false);
    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        std::stringstream out_info;
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}

INSTANTIATE_TEST_SUITE_P(BlockSizes, DiagoElpaNativeUpperTest, ::testing::Values(1, 2, 3));

#ifdef __ROCM
class DiagoElpaNativeAmdGpuTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        if (std::getenv("ABACUS_TEST_ELPA_AMD_GPU") == nullptr)
        {
            GTEST_SKIP() << "Set ABACUS_TEST_ELPA_AMD_GPU on a node with AMD GPUs and an AMD GPU ELPA build.";
        }
#if !defined(__linux__) || ELPA_WITH_NVIDIA_GPU_VERSION || !ELPA_WITH_AMD_GPU_VERSION \
    || ELPA_API_VERSION < 20241103
        GTEST_SKIP() << "Native AMD GPU ELPA coverage requires Linux, AMD GPU ELPA and API >= 20241103.";
#else
        base_device::DeviceContext::instance().init();
        elpa_gpu_option_calls = 0;
        elpa_gpu_device_calls = 0;
        elpa_gpu_setup_calls = 0;
        observe_elpa_gpu = true;
#endif
    }

    void TearDown() override
    {
#if defined(__linux__) && ELPA_API_VERSION >= 20241103 && ELPA_WITH_AMD_GPU_VERSION \
    && !ELPA_WITH_NVIDIA_GPU_VERSION
        if (observe_elpa_gpu)
        {
            observe_elpa_gpu = false;
            EXPECT_GT(elpa_gpu_option_calls, 0) << "The solve did not request AMD GPU ELPA";
            EXPECT_GT(elpa_gpu_device_calls, 0) << "The solve did not select an ELPA GPU device";
            EXPECT_GT(elpa_gpu_setup_calls, 0) << "The solve did not call ELPA GPU setup";
        }
#endif
    }
};

TEST_F(DiagoElpaNativeAmdGpuTest, MatchesLapack)
{
    DiagoPrepare<std::complex<double>> dp(0, 0, 2, 0, "genelpa", "H-KPoints-Si2.dat", "S-KPoints-Si2.dat");
    ASSERT_TRUE(dp.produce_HS());
    dp.diago_native_with_poisoned_lower(true);
    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        std::stringstream out_info;
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}

TEST_F(DiagoElpaNativeAmdGpuTest, RealMatchesLapack)
{
    DiagoPrepare<double> dp(0, 0, 2, 0, "genelpa", "H-GammaOnly-Si2.dat", "S-GammaOnly-Si2.dat");
    ASSERT_TRUE(dp.produce_HS());
    dp.pb2d();
    dp.distribute_data();
    dp.hmtest.h_local = dp.h_local;
    dp.hmtest.s_local = dp.s_local;
    ModuleBase::MatrixBlock<double> h_mat;
    ModuleBase::MatrixBlock<double> s_mat;
    dp.hmtest.matrix(h_mat, s_mat);
    int overlap_factor = 0;
    hsolver::DiagoElpaNative<double> solver(dp.nlocal, dp.nbands, true, overlap_factor);
    solver.diag(h_mat, s_mat, dp.psi, dp.e_solver.data());
    if (dp.myrank == 0)
    {
        dp.diago_lapack();
        std::stringstream out_info;
        EXPECT_TRUE(dp.compare_eigen(out_info)) << out_info.str();
    }
}
#endif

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
