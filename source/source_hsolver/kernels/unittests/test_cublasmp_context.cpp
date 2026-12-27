#include "source_hsolver/kernels/cublasmp_context.h"
#include "source_base/module_device/device.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_reduce.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <sstream>

namespace
{
int creations = 0;
int live_handles = 0;
int peak_handles = 0;
}

extern "C" cublasMpStatus_t __real_cublasMpCreate(cublasMpHandle_t*, cudaStream_t);
extern "C" cublasMpStatus_t __wrap_cublasMpCreate(cublasMpHandle_t* handle, cudaStream_t stream)
{
    const cublasMpStatus_t status = __real_cublasMpCreate(handle, stream);
    if (status == CUBLASMP_STATUS_SUCCESS)
    {
        ++creations;
        ++live_handles;
        peak_handles = std::max(peak_handles, live_handles);
    }
    return status;
}

extern "C" cublasMpStatus_t __real_cublasMpDestroy(cublasMpHandle_t);
extern "C" cublasMpStatus_t __wrap_cublasMpDestroy(cublasMpHandle_t handle)
{
    const cublasMpStatus_t status = __real_cublasMpDestroy(handle);
    if (status == CUBLASMP_STATUS_SUCCESS)
    {
        --live_handles;
    }
    return status;
}

class CublasmpLifecycle : public testing::Test
{
  protected:
    Parallel_Blkcyclic layout;
    std::ostringstream log;
    int device = -1;

    void SetUp() override
    {
        ASSERT_EQ(live_handles, 0);
        creations = 0;
        peak_handles = 0;
        device = base_device::DeviceContext::instance().get_device_id();
        ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
        const int status = layout.init(64, 64, 32, MPI_COMM_WORLD, false);
        ASSERT_EQ(status, 0);
    }

    void TearDown() override
    {
        EXPECT_EQ(live_handles, 0);
        EXPECT_LE(peak_handles, 1);
        EXPECT_EQ(cudaSetDevice(device), cudaSuccess);
    }
};

TEST_F(CublasmpLifecycle, ReusesAndCollectivelyRebuildsForOneRankDescriptorChange)
{
    const ModuleBase::CommunicationDomain comm = ModuleBase::world_comm_domain();
    const int rank = comm.rank();
    const int* descriptor = layout.desc();
    std::array<int, 9> changed_descriptor{};
    std::copy_n(descriptor, changed_descriptor.size(), changed_descriptor.begin());
    if (rank == 0)
    {
        ++changed_descriptor[8];
    }
    hsolver::CublasmpContext context;
    CublasMpResources& first = context.acquire(device, descriptor, log);
    const cudaStream_t first_stream = first.stream;
    CublasMpResources& reused = context.acquire(device, descriptor, log);
    EXPECT_EQ(reused.stream, first_stream);
    EXPECT_EQ(creations, 1);
    const int* changed = changed_descriptor.data();
    context.acquire(device, changed, log);
    EXPECT_EQ(creations, 2);
    EXPECT_EQ(live_handles, 1);
    context.release();
    context.release();
    EXPECT_EQ(live_handles, 0);
    context.acquire(device, changed, log);
    EXPECT_EQ(creations, 3);
}

TEST_F(CublasmpLifecycle, RebuildsForChangedBlacsGrid)
{
    Parallel_Blkcyclic transposed_layout;
    const int status = transposed_layout.init(64, 64, 32, MPI_COMM_WORLD, true);
    ASSERT_EQ(status, 0);
    const int* descriptor = layout.desc();
    const int* transposed_descriptor = transposed_layout.desc();
    hsolver::CublasmpContext context;
    context.acquire(device, descriptor, log);
    context.acquire(device, transposed_descriptor, log);
    EXPECT_EQ(creations, 2);
    EXPECT_EQ(live_handles, 1);
}

TEST_F(CublasmpLifecycle, RebuildsForDeviceChangeAndRestoresDeviceOnRelease)
{
    const ModuleBase::CommunicationDomain comm = ModuleBase::world_comm_domain();
    const int size = comm.size();
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    int unavailable = devices < 2 || devices < size;
    Parallel_Reduce::reduce_max(unavailable);
    if (unavailable)
    {
        GTEST_SKIP() << "Device migration needs at least two visible GPUs on this node";
    }
    const int changed_device = (device + 1) % devices;
    const int* descriptor = layout.desc();
    hsolver::CublasmpContext context;
    context.acquire(device, descriptor, log);
    context.acquire(changed_device, descriptor, log);
    EXPECT_EQ(creations, 2);
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    context.release();
    int current_device = -1;
    ASSERT_EQ(cudaGetDevice(&current_device), cudaSuccess);
    EXPECT_EQ(current_device, device);
    EXPECT_EQ(live_handles, 0);
}

TEST_F(CublasmpLifecycle, InitializesWithinTheBlacsDomain)
{
    const Parallel::ParaWorld domain = Parallel::ParaWorld::make_mpi("local", MPI_COMM_SELF);
    Parallel_Blkcyclic local_layout;
    const int status = local_layout.init(64, 64, 32, domain.comm(), false);
    ASSERT_EQ(status, 0);
    CublasMpResources resources;
    const int* descriptor = local_layout.desc();
    init_cublasmp_resources(resources, device, descriptor, log, domain);
    int ranks = 0;
    EXPECT_EQ(ncclCommCount(resources.nccl_comm, &ranks), ncclSuccess);
    EXPECT_EQ(ranks, domain.size());
    finalize_cublasmp_resources(resources);
}

TEST_F(CublasmpLifecycle, LocalResourcesHaveCallLocalLifetime)
{
    const int* descriptor = layout.desc();
    for (int call = 0; call < 2; ++call)
    {
        CublasMpResources resources;
        init_cublasmp_resources(resources, device, descriptor, log);
        EXPECT_EQ(live_handles, 1);
        finalize_cublasmp_resources(resources);
        EXPECT_FALSE(resources.is_initialized);
        EXPECT_EQ(resources.stream, nullptr);
        EXPECT_EQ(live_handles, 0);
        finalize_cublasmp_resources(resources);
    }
    EXPECT_EQ(creations, 2);
}
