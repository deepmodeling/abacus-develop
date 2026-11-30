#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_IMPL_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_IMPL_H

// Private to the LaConnector sources: the library handles of a LaBackend.

#include "source_base/module_external/la/la_backend.h"

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#endif

#if defined(__CUDA)
#include <cublas_v2.h>
#include <cusolverDn.h>
#elif defined(__ROCM)
#include <hipblas/hipblas.h>
#include <hipsolver/hipsolver.h>
#endif

#include <cstddef>
#include <stdexcept>
#include <string>

namespace ModuleBase
{

namespace la_detail
{
#if defined(__CUDA)
using GpuBlasHandle = cublasHandle_t;
using GpuSolverHandle = cusolverDnHandle_t;
#elif defined(__ROCM)
using GpuBlasHandle = hipblasHandle_t;
using GpuSolverHandle = hipsolverHandle_t;
#endif
} // namespace la_detail

struct LaBackend::Impl
{
#ifdef __DDLA
    //! LibDDLA handle of the ddla_cpu and ddla_gpu kinds.
    DdlaContext ddla;
    const DdlaContext* borrowed_ddla = nullptr;

    const DdlaContext& ddla_context() const
    {
        return borrowed_ddla != nullptr ? *borrowed_ddla : ddla;
    }
#endif
#if defined(__CUDA) || defined(__ROCM)
    //! Handles of the gpu kind, on the default stream of the device that
    //! ABACUS bound to this process.
    la_detail::GpuBlasHandle blas = nullptr;
    la_detail::GpuSolverHandle solver = nullptr;
#endif
    //! Scratch in the memory of the bound kind, shared by the operations on
    //! the backend (la_detail::workspace); freed by release().
    void* workspace = nullptr;
    std::size_t workspace_bytes = 0;
};

namespace la_detail
{

//! Error for an operation that a kind cannot run.
inline std::invalid_argument unsupported(const char* op, const LaKind kind, const std::string& why)
{
    return std::invalid_argument(std::string("LaConnector::") + op + " on kind " + la_kind_name(kind) + ": " + why);
}

} // namespace la_detail

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_IMPL_H
