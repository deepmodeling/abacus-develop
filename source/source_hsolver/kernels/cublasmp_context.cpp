#include "cublasmp_context.h"

#ifdef __CUBLASMP
#include "source_base/module_device/device_check.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>

extern "C"
{
#include "source_hsolver/module_genelpa/cblacs.h"
}

namespace
{
void check_cublasmp(const cublasMpStatus_t status, const char* operation)
{
    if (status != CUBLASMP_STATUS_SUCCESS)
    {
        const int error = static_cast<int>(status);
        std::fprintf(stderr, "%s failed with cuBLASMp status %d\n", operation, error);
        // Do not unwind distributed owners after a failure on only one rank.
        std::exit(EXIT_FAILURE);
    }
}
}

void init_cublasmp_resources(CublasMpResources& resources,
                            const int device,
                            const int* desc,
                            std::ostream& log)
{
    if (!resources.is_initialized)
    {
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("mp", MPI_COMM_WORLD);
        init_cublasmp_resources(resources, device, desc, log, world);
    }
}

void init_cublasmp_resources(CublasMpResources& resources,
                            const int device,
                            const int* desc,
                            std::ostream& log,
                            const Parallel::ParaWorld& comm)
{
    if (resources.is_initialized)
    {
        return;
    }

    int nprows = 0;
    int npcols = 0;
    int myprow = 0;
    int mypcol = 0;
    Cblacs_gridinfo(desc[1], &nprows, &npcols, &myprow, &mypcol);
    log << "nprows = " << nprows << std::endl;
    log << "npcols = " << npcols << std::endl;
    log << "myprow = " << myprow << std::endl;
    log << "mypcol = " << mypcol << std::endl;
    log << "device = " << device << std::endl;

    const int rank = comm.rank();
    const int size = comm.size();
    CHECK_CUDA(cudaSetDevice(device));
    CHECK_CUDA(cudaStreamCreate(&resources.stream));

    ncclUniqueId id;
    if (rank == 0)
    {
        CHECK_NCCL(ncclGetUniqueId(&id));
    }
    char* id_bytes = reinterpret_cast<char*>(&id);
    const int id_size = sizeof(id);
    Parallel::bcast_char(id_bytes, id_size, comm);
    CHECK_NCCL(ncclCommInitRank(&resources.nccl_comm, size, id, rank));

    const cublasMpStatus_t handle_status = cublasMpCreate(&resources.cublasmp_handle, resources.stream);
    check_cublasmp(handle_status, "cublasMpCreate");
    const cublasMpStatus_t grid_status = cublasMpGridCreate(nprows,
                                                         npcols,
                                                         CUBLASMP_GRID_LAYOUT_ROW_MAJOR,
                                                         resources.nccl_comm,
                                                         &resources.cublasmp_grid);
    check_cublasmp(grid_status, "cublasMpGridCreate");
    CHECK_CUSOLVER(cusolverMpCreate(&resources.cusolvermp_handle, device, resources.stream));
    CHECK_CUSOLVER(cusolverMpCreateDeviceGrid(resources.cusolvermp_handle,
                                            &resources.cusolvermp_grid,
                                            resources.nccl_comm,
                                            nprows,
                                            npcols,
                                            CUSOLVERMP_GRID_MAPPING_ROW_MAJOR));
    resources.is_initialized = true;
}

void finalize_cublasmp_resources(CublasMpResources& resources)
{
    if (!resources.is_initialized)
    {
        return;
    }

    CHECK_CUDA(cudaStreamSynchronize(resources.stream));
    const cublasMpStatus_t grid_status = cublasMpGridDestroy(resources.cublasmp_grid);
    check_cublasmp(grid_status, "cublasMpGridDestroy");
    const cublasMpStatus_t handle_status = cublasMpDestroy(resources.cublasmp_handle);
    check_cublasmp(handle_status, "cublasMpDestroy");
    CHECK_CUSOLVER(cusolverMpDestroyGrid(resources.cusolvermp_grid));
    CHECK_CUSOLVER(cusolverMpDestroy(resources.cusolvermp_handle));
    CHECK_NCCL(ncclCommDestroy(resources.nccl_comm));
    CHECK_CUDA(cudaStreamDestroy(resources.stream));
    resources = CublasMpResources();
}

namespace hsolver
{
CublasmpContext::~CublasmpContext()
{
    release();
}

void CublasmpContext::release()
{
    if (resources_.is_initialized)
    {
        int current_device = -1;
        CHECK_CUDA(cudaGetDevice(&current_device));
        CHECK_CUDA(cudaSetDevice(device_));
        finalize_cublasmp_resources(resources_);
        CHECK_CUDA(cudaSetDevice(current_device));
    }
}

CublasMpResources& CublasmpContext::acquire(const int device, const int* desc, std::ostream& log)
{
    std::array<int, 4> grid{};
    Cblacs_gridinfo(desc[1], &grid[0], &grid[1], &grid[2], &grid[3]);
    int rebuild = !resources_.is_initialized || device != device_ || grid != grid_
                  || !std::equal(descriptor_.begin(), descriptor_.end(), desc);
    // A local device or layout change makes every participating rank rebuild.
    Parallel_Reduce::reduce_max(rebuild);
    if (rebuild)
    {
        release();
        device_ = device;
        grid_ = grid;
        std::copy_n(desc, descriptor_.size(), descriptor_.begin());
        init_cublasmp_resources(resources_, device, desc, log);
    }
    return resources_;
}
} // namespace hsolver
#endif
