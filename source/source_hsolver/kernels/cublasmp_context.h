#ifndef HSOLVER_LINALG_CUBLASMP_CONTEXT_H
#define HSOLVER_LINALG_CUBLASMP_CONTEXT_H

#ifdef __CUDA
#include <cuda_runtime.h>
#endif
#ifdef __CUBLASMP
#include <cublasmp.h>
#include <cusolverMp.h>
#include <nccl.h>
#include <array>
#include <ostream>
#endif

// Available in CPU builds so the tensor algebra interfaces have one signature.
struct CublasMpResources
{
    bool is_initialized = false;
#ifdef __CUDA
    cudaStream_t stream = nullptr;
#endif
#ifdef __CUBLASMP
    ncclComm_t nccl_comm = nullptr;
    cublasMpHandle_t cublasmp_handle = nullptr;
    cublasMpGrid_t cublasmp_grid = nullptr;
    cusolverMpHandle_t cusolvermp_handle = nullptr;
    cusolverMpGrid_t cusolvermp_grid = nullptr;
#endif
};

#ifdef __CUBLASMP
// These distributed algebra resources are collective on MPI_COMM_WORLD.
void init_cublasmp_resources(CublasMpResources& resources, int device, const int* desc, std::ostream& log);
void finalize_cublasmp_resources(CublasMpResources& resources);

namespace hsolver
{
// Owns handles and their device/layout identity, independently of any solver workflow.
class CublasmpContext
{
  public:
    CublasmpContext() = default;
    ~CublasmpContext();
    CublasmpContext(const CublasmpContext&) = delete;
    CublasmpContext& operator=(const CublasmpContext&) = delete;

    CublasMpResources& acquire(int device, const int* desc, std::ostream& log);
    void release();

  private:
    CublasMpResources resources_;
    int device_ = -1;
    std::array<int, 9> descriptor_{};
    std::array<int, 4> grid_{};
};
} // namespace hsolver
#endif

#endif
