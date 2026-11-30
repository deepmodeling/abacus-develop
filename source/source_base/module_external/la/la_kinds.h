#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_KINDS_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_KINDS_H

// Private to the LaConnector sources: the operations of each kind, with the
// arguments of the public LaConnector functions (see la_connector.h). The
// dispatcher has already checked that every descriptor uses one backend.

#include "source_base/macros.h"
#include "source_base/module_external/la/la_backend.h"

#include <cstddef>

namespace ModuleBase
{

namespace la_detail
{
//! Memory of a kind; backend may be null for the native kind. allocate
//! zeroes the memory.
void* allocate(const LaBackend* backend, LaKind kind, std::size_t bytes);
void deallocate(const LaBackend* backend, LaKind kind, void* data) noexcept;
void copy_from_host(const LaBackend* backend, LaKind kind, void* dst, const void* host, std::size_t bytes);
void copy_to_host(const LaBackend* backend, LaKind kind, void* host, const void* src, std::size_t bytes);
void fill_zero(const LaBackend* backend, LaKind kind, void* data, std::size_t bytes);
void synchronize(const LaBackend* backend, LaKind kind);

//! At least bytes of scratch in the memory of the backend's kind, not
//! zeroed. It is shared by every operation on the backend and valid until
//! the next call; it only grows, waiting for queued work before it does.
void* workspace(const LaBackend* backend, std::size_t bytes);

//! Bytes rounded up so that consecutive workspace pieces stay aligned.
inline std::size_t aligned(const std::size_t bytes)
{
    return (bytes + 255) / 256 * 256;
}
} // namespace la_detail

#ifdef __MPI

#define ABACUS_LA_KIND_OPERATIONS                                                                                      \
    using Real = typename GetTypeReal<T>::type;                                                                        \
    static void pgemm(char transa, char transb, int m, int n, int k, const T& alpha, const T* A, int ia, int ja,      \
                      const LaDesc& descA, const T* B, int ib, int jb, const LaDesc& descB, const T& beta, T* C,       \
                      int ic, int jc, const LaDesc& descC);                                                            \
    static void pgeadd(char trans, int m, int n, const T& alpha, const T* A, int ia, int ja, const LaDesc& descA,    \
                       const T& beta, T* C, int ic, int jc, const LaDesc& descC);                                     \
    static void pdam(int n, const T& alpha, T* A, const LaDesc& descA);                                               \
    static void pdgmm(char side, int m, int n, const T* A, const LaDesc& descA, const Real* x, T* C,                  \
                      const LaDesc& descC);                                                                            \
    static void ptrtrs(char side, char uplo, char trans, char diag, int m, int n, const T* A, const LaDesc& descA,   \
                       T* B, const LaDesc& descB);                                                                     \
    static int pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv);                                            \
    static void pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B,           \
                       const LaDesc& descB);                                                                           \
    static int ppotrf(char uplo, int n, T* A, const LaDesc& descA);                                                   \
    static void ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB);       \
    static void phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB);            \
    static int pheevd(char uplo, int n, int nev, T* A, const LaDesc& descA, Real* w, T* Z, const LaDesc& descZ);      \
    static int phegvd(char uplo, int n, int nev, T* A, const LaDesc& descA, T* B, const LaDesc& descB, Real* w,      \
                      T* Z, const LaDesc& descZ);

//! ScaLAPACK on host memory (la_native.cpp).
template <typename T>
struct LaNative
{
    ABACUS_LA_KIND_OPERATIONS
};

#ifdef __DDLA
//! LibDDLA with the backend's handle, CPU or GPU (la_ddla.cpp).
template <typename T>
struct LaDdla
{
    ABACUS_LA_KIND_OPERATIONS
};
#endif

#if defined(__CUDA) || defined(__ROCM)
//! The GPU vendor libraries on a 1 x 1 grid (la_gpu.cpp). The local block is
//! the whole matrix with leading dimension lld.
template <typename T>
struct LaGpu
{
    ABACUS_LA_KIND_OPERATIONS
};
#endif

#undef ABACUS_LA_KIND_OPERATIONS

#endif // __MPI

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_KINDS_H
