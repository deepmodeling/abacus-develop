#include "source_hsolver/diago_cusolvermp.h"
#include "source_hsolver/kernels/cusolvermp_context.h"
#include "source_base/module_device/device.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "gtest/gtest.h"
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <complex>
#include <cstdio>
#include <sstream>
#include <vector>

namespace
{
int rank = 0;
int creations = 0;
int live_handles = 0;
int peak_handles = 0;
bool fail_allocation = false;
}

extern "C" cusolverStatus_t __real_cusolverMpCreate(cusolverMpHandle_t*, int, cudaStream_t);
extern "C" cusolverStatus_t __wrap_cusolverMpCreate(cusolverMpHandle_t* handle, int device, cudaStream_t stream)
{
    const cusolverStatus_t status = __real_cusolverMpCreate(handle, device, stream);
    if (status == CUSOLVER_STATUS_SUCCESS)
    {
        ++creations;
        ++live_handles;
        peak_handles = std::max(peak_handles, live_handles);
    }
    return status;
}

extern "C" cusolverStatus_t __real_cusolverMpDestroy(cusolverMpHandle_t);
extern "C" cusolverStatus_t __wrap_cusolverMpDestroy(cusolverMpHandle_t handle)
{
    if (fail_allocation)
    {
        std::fprintf(stderr, "unexpected distributed cleanup after allocation failure\n");
        std::fflush(stderr);
    }
    const cusolverStatus_t status = __real_cusolverMpDestroy(handle);
    if (status == CUSOLVER_STATUS_SUCCESS)
    {
        --live_handles;
    }
    return status;
}

extern "C" cudaError_t __real_cudaMalloc(void**, std::size_t);
extern "C" cudaError_t __wrap_cudaMalloc(void** pointer, std::size_t bytes)
{
    if (fail_allocation)
    {
        *pointer = nullptr;
        std::fprintf(stderr, "rank-local allocation failure injected\n");
        return cudaErrorMemoryAllocation;
    }
    return __real_cudaMalloc(pointer, bytes);
}

class CusolvermpLifecycle : public testing::Test
{
  protected:
    Parallel_Blkcyclic layout;

    void SetUp() override
    {
        EXPECT_EQ(live_handles, 0);
        creations = 0;
        peak_handles = 0;
        const int status = layout.init(64, 64, 32, MPI_COMM_WORLD, false);
        ASSERT_EQ(status, 0);
    }

    template <typename T>
    void solve(const bool changed, const bool pad_rank_zero)
    {
        const int rows = layout.nrloc() + (pad_rank_zero && rank == 0 ? 1 : 0);
        const int cols = layout.ncloc();
        std::array<int, 9> descriptor;
        const int* source_descriptor = layout.desc();
        std::copy_n(source_descriptor, descriptor.size(), descriptor.begin());
        descriptor[8] = rows;
        std::vector<T> h(rows * cols, T(0));
        std::vector<T> s(rows * cols, T(0));
        for (int col = 0; col < cols; ++col)
        {
            for (int row = 0; row < layout.nrloc(); ++row)
            {
                const int global_row = layout.irglb(row);
                const int global_col = layout.icglb(col);
                if (global_row == global_col)
                {
                    h[col * rows + row] = changed ? T(2.0 * (global_row + 1) + 0.5) : T(global_row + 1);
                    s[col * rows + row] = changed ? T(2.0) : T(1.0);
                }
            }
        }
        const std::size_t local_rows = rows;
        const std::size_t local_cols = cols;
        ModuleBase::MatrixBlock<T> hm = {h.data(), local_rows, local_cols, descriptor.data()};
        ModuleBase::MatrixBlock<T> sm = {s.data(), local_rows, local_cols, descriptor.data()};
        psi::Psi<T> wave(1, cols, rows, rows, true);
        std::vector<double> eigenvalues(64);
        hsolver::DiagoCusolverMP<T> solver(64, 64);
        solver.diag(hm, sm, wave, eigenvalues.data());
        for (int index = 0; index < 64; ++index)
        {
            const double expected = index + 1.0 + (changed ? 0.25 : 0.0);
            EXPECT_NEAR(eigenvalues[index], expected, 1.0e-10);
        }
    }
};

TEST_F(CusolvermpLifecycle, ReusesChangedMatricesAndRebuildsOnOneRank)
{
    {
        hsolver::CusolvermpContextScope scope;
        solve<double>(false, false);
        solve<double>(true, false);
        EXPECT_EQ(creations, 1);
        solve<double>(true, true);
        EXPECT_EQ(creations, 2);
        EXPECT_EQ(live_handles, 1);
    }
    EXPECT_EQ(live_handles, 0);
}

TEST_F(CusolvermpLifecycle, ReleasesComplexCacheBeforeAnotherWorkflow)
{
    hsolver::CusolvermpContextScope scope;
    solve<std::complex<double>>(false, false);
    solve<std::complex<double>>(true, false);
    EXPECT_EQ(creations, 1);
    hsolver::release_cusolvermp_contexts();
    EXPECT_EQ(live_handles, 0);
    hsolver::release_cusolvermp_contexts();
    EXPECT_EQ(live_handles, 0);
    solve<std::complex<double>>(true, false);
    EXPECT_EQ(creations, 2);
}

TEST_F(CusolvermpLifecycle, DirectCallsReleaseEachSolver)
{
    solve<double>(false, false);
    EXPECT_EQ(live_handles, 0);
    solve<double>(true, false);
    EXPECT_EQ(live_handles, 0);
    EXPECT_EQ(creations, 2);
}

#ifdef __CUBLASMP
TEST_F(CusolvermpLifecycle, ReleasesAlgebraResourcesOnDiagonalizationAndDriverExit)
{
    const int device = base_device::DeviceContext::instance().get_device_id();
    const int* descriptor = layout.desc();
    std::ostringstream log;
    EXPECT_EQ(hsolver::cublasmp_context(), nullptr);
    {
        hsolver::CusolvermpContextScope scope;
        hsolver::CublasmpContext* context = hsolver::cublasmp_context();
        ASSERT_NE(context, nullptr);
        solve<std::complex<double>>(false, false);
        hsolver::release_cusolvermp_contexts();
        EXPECT_EQ(live_handles, 0);
        context->acquire(device, descriptor, log);
        context->acquire(device, descriptor, log);
        EXPECT_EQ(creations, 2);
        EXPECT_EQ(live_handles, 1);
        solve<double>(false, false);
        EXPECT_EQ(creations, 3);
        EXPECT_EQ(live_handles, 1);
        hsolver::release_cusolvermp_contexts();
        context->acquire(device, descriptor, log);
        EXPECT_EQ(creations, 4);
    }
    EXPECT_EQ(live_handles, 0);
    EXPECT_EQ(peak_handles, 1);
    EXPECT_EQ(hsolver::cublasmp_context(), nullptr);
}
#endif

// Run separately: this test must exit through production CHECK_CUDA, without cleanup.
TEST_F(CusolvermpLifecycle, DISABLED_RankLocalAllocationFailure)
{
    hsolver::CusolvermpContextScope scope;
    solve<double>(false, false);
    fail_allocation = rank == 0;
    solve<double>(true, false);
    FAIL() << "The injected CUDA error did not terminate the solve";
}

int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    int processes = 1;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    int devices = 0;
    const cudaError_t status = cudaGetDeviceCount(&devices);
    int unavailable = status != cudaSuccess || devices < processes;
    Parallel_Reduce::reduce_max(unavailable);
    if (unavailable)
    {
        Parallel_Global::finalize_mpi();
        return 77;
    }
    base_device::DeviceContext::instance().init();
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
