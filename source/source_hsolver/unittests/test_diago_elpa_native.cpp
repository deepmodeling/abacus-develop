#include "diago_prepare.h"
#include "source_base/module_device/device.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_hsolver/diago_elpa_native.h"

#ifdef __ROCM
#include <elpa/elpa_version.h>
#if ELPA_API_VERSION >= 20221101
#include <elpa/elpa_configured_options.h>
#endif
#include <cstdlib>
#endif

#include <gtest/gtest.h>
#include <complex>
#include <stdexcept>
#include <string>

TEST(DiagoElpaNative, RejectsUninitializedGpuBeforeMatrixAccess)
{
    if (base_device::DeviceContext::instance().get_device_id() >= 0)
    {
        GTEST_SKIP() << "A preceding GPU test already initialized the process-wide device context.";
    }

    ModuleBase::MatrixBlock<double> h{};
    ModuleBase::MatrixBlock<double> s{};
    psi::Psi<double> psi;
    double eigenvalue = 0.0;
    hsolver::DiagoElpaNative<double> solver(1, 1, true);
    try
    {
        solver.diag(h, s, psi, &eigenvalue);
        FAIL() << "An uninitialized GPU must not reach the ELPA solve";
    }
    catch (const std::runtime_error& error)
    {
        const std::string message = error.what();
        EXPECT_NE(message.find("DeviceContext"), std::string::npos);
    }
}

template <typename T>
void DiagoPrepare<T>::diago_native_with_poisoned_lower(const bool use_gpu)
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
