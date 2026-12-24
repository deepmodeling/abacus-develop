//=======================
// AUTHOR : Huanjing Gong
// DATE :   2026-03-17
//=======================

#ifndef EXXLRIDETAIL_H
#define EXXLRIDETAIL_H

#include "conv_coulomb_pot_k.h"
#include "source_base/constants.h"

#include <mpi.h>
#include <cmath>
#include <vector>
#include <map>
#include <string>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#if defined(__CUDA) && defined(__GPU_RI) && defined(__DDLA_RI)
#include <cuda_runtime_api.h>
#endif

#if defined(__GLIBC__)
#include <malloc.h>
#endif

    class UnitCell;
    class K_Vectors;

namespace ExxLriDetail
{
class CudaPool
{
  public:
#if defined(__CUDA) && defined(__GPU_RI) && defined(__DDLA_RI) && defined(CUDART_VERSION) && CUDART_VERSION >= 11020
    CudaPool() = default;
    CudaPool(const CudaPool&) = delete;
    CudaPool& operator=(const CudaPool&) = delete;
    ~CudaPool() { release(false); }
    void retain()
    {
        if (pool_) return;
        int driver = 0;
        if (!available(cudaDriverGetVersion(&driver)) || driver < 11020) return;
        int device = 0;
        if (!available(cudaGetDevice(&device))) return;
        int supported = 0;
        if (!available(cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, device)) || !supported) return;
        cudaMemPool_t active = nullptr;
        cudaMemPool_t standard = nullptr;
        if (!available(cudaDeviceGetMemPool(&active, device))) return;
        if (!available(cudaDeviceGetDefaultMemPool(&standard, device))) return;
        if (active != standard) return;
        std::uint64_t threshold = 0;
        if (!available(cudaMemPoolGetAttribute(active, cudaMemPoolAttrReleaseThreshold, &threshold))) return;
        if (threshold != 0) return;
        threshold = UINT64_MAX;
        if (!available(cudaMemPoolSetAttribute(active, cudaMemPoolAttrReleaseThreshold, &threshold))) return;
        pool_ = active;
    }
    void release(bool trim)
    {
        if (!pool_) return;
        const cudaMemPool_t owned = pool_;
        pool_ = nullptr; // Only attempt cleanup once, including during exception unwinding.
        std::uint64_t value = 0;
        const cudaError_t query = cudaMemPoolGetAttribute(owned, cudaMemPoolAttrReleaseThreshold, &value);
        if (!cleanup_ok(query, "cannot confirm release threshold", trim) || value != UINT64_MAX) return;
        value = 0;
        const cudaError_t restore = cudaMemPoolSetAttribute(owned, cudaMemPoolAttrReleaseThreshold, &value);
        if (!cleanup_ok(restore, "cannot confirm threshold restoration", trim)) return;
        if (trim) cleanup_ok(cudaMemPoolTrimTo(owned, 0), "optional pool trim failed", false);
    }
  private:
    cudaMemPool_t pool_ = nullptr;
    static bool cleanup_ok(cudaError_t status, const char* operation, bool report_work_errors)
    {
        if (status == cudaSuccess) return true;
        if (status == cudaErrorCudartUnloading) return false;
        const char* detail = cudaGetErrorString(status);
        if (report_work_errors && status != cudaErrorNotSupported && status != cudaErrorInvalidValue
            && status != cudaErrorInvalidResourceHandle)
            throw std::runtime_error(std::string("EXX CUDA pool: ") + operation + ": " + detail);
        std::fprintf(stderr, "EXX CUDA pool: %s: %s\n", operation, detail);
        return false;
    }
    static bool available(cudaError_t error)
    {
        if (error == cudaErrorNotSupported || error == cudaErrorCudartUnloading) return false;
        if (error != cudaSuccess)
            throw std::runtime_error(std::string("EXX CUDA memory pool: ") + cudaGetErrorString(error));
        return true;
    }
#else
    void retain() {}
    void release(bool) {}
#endif
};

using CoulombParam
    = std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>;

inline void trim_malloc_cache()
{
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}

extern double default_spencer_rcut(const UnitCell& ucell, const K_Vectors& kv);

class IonCache
{
  public:
    static std::vector<double> signature(const UnitCell& ucell, const K_Vectors& kv, int nspin,
                                         bool calculate_force, bool calculate_stress, bool unfolded_td);
    bool reusable(const std::vector<double>& candidate, bool write_cv, MPI_Comm comm) const;
    void clear() { signature_.clear(); }
    void commit(std::vector<double>& candidate) { signature_.swap(candidate); }

    // A caller may retain the writable reference across subsequent rebuilds.
    void expose() { exposed_ = true; }

  private:
    std::vector<double> signature_;
    bool exposed_ = false;
};

extern CoulombParam build_center2_cut_coulomb_param(const CoulombParam& coulomb_param,
                                             const UnitCell& ucell,
                                             const K_Vectors& kv,
                                             bool* synthesized_rcut = nullptr);
}

#endif
