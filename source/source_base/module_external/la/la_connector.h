#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_CONNECTOR_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_CONNECTOR_H

#include "source_base/macros.h"
#include "source_base/module_external/la/la_backend.h"
#include "source_base/module_external/la/la_matrix.h"

#include <exception>
#include <string>

namespace ModuleBase
{

//! T itself, in a context where it is not deduced: scalar arguments then take
//! the matrices' type, so that a real alpha works for complex matrices.
template <typename T>
struct LaSame
{
    using type = T;
};

#ifdef __MPI
//! Distributed linear algebra with one signature for every backend.
//!
//! Every matrix argument is the local block of a block-cyclic matrix and its
//! LaDesc. The backend of the descriptors selects the library (LaKind); a
//! null or unbound backend runs ScaLAPACK. Matrix pointers and LU pivots are
//! in that backend's memory: host memory for native and ddla_cpu, device
//! memory for ddla_gpu and gpu, so on a GPU backend matrices go in and come
//! out on the device. Use LaMatrix / LaVector to own such memory. Eigenvalues
//! and returned info values are host values, the same on every process.
//!
//! All descriptors of one call must share one backend and its BLACS grid
//! (pgemr2d excepted). Offsets (ia, ja, ...) are one-based global indices as
//! in ScaLAPACK. T is double or std::complex<double>. Option letters (trans,
//! side, uplo, diag) are those of ScaLAPACK, upper or lower case. An output
//! must not overlap an input unless the function says so; passing the same
//! pointer for both is rejected. A process without a local block may pass
//! null for its operands.
//!
//! Work may still run on the device when a call returns; LaMatrix::download
//! and synchronize() wait for it, and so does every call that returns a host
//! value (info, eigenvalues). An invalid argument, or an operation that the
//! kind cannot run, throws std::invalid_argument naming the operation; a
//! library error throws std::runtime_error or, for the gpu kind, stops ABACUS
//! as the vendor-library wrappers do. Callers report exceptions with
//! LaConnector::checked.
namespace LaConnector
{

namespace detail
{
//! Report e from where as an ABACUS error and stop (ModuleBase::WARNING_QUIT).
[[noreturn]] void quit(const std::string& where, const std::exception& e);
} // namespace detail

//! Run f, which calls LaConnector, and return its result; an exception from
//! it stops ABACUS with where and the exception's message.
template <typename F>
auto checked(const std::string& where, F&& f) -> decltype(f())
{
    try
    {
        return f();
    }
    catch (const std::exception& e)
    {
        detail::quit(where, e);
    }
}

//! Wait until the backend of desc has finished all work queued on it.
void synchronize(const LaDesc& desc);

//! Set the local block of A (desc.local_size() elements) to zero.
template <typename T>
void zero(T* A, const LaDesc& descA);

//! C(ic:, jc:) = alpha * op(A(ia:, ja:)) * op(B(ib:, jb:)) + beta * C(ic:, jc:),
//! op = 'N', 'T' or 'C'; C is m x n and op(A) is m x k (PxGEMM).
template <typename T>
void pgemm(char transa,
           char transb,
           int m,
           int n,
           int k,
           const typename LaSame<T>::type& alpha,
           const T* A,
           int ia,
           int ja,
           const LaDesc& descA,
           const T* B,
           int ib,
           int jb,
           const LaDesc& descB,
           const typename LaSame<T>::type& beta,
           T* C,
           int ic,
           int jc,
           const LaDesc& descC);

//! pgemm on whole matrices (all offsets 1).
template <typename T>
void pgemm(char transa,
           char transb,
           int m,
           int n,
           int k,
           const typename LaSame<T>::type& alpha,
           const T* A,
           const LaDesc& descA,
           const T* B,
           const LaDesc& descB,
           const typename LaSame<T>::type& beta,
           T* C,
           const LaDesc& descC);

//! C(ic:, jc:) = beta * C(ic:, jc:) + alpha * op(A(ia:, ja:)), op = 'N', 'T'
//! or 'C'; C is m x n (PxGEADD). With beta = 0 C is not read; with trans
//! 'T' / 'C' this is the transposition PxTRANU / PxTRANC. A and C may be the
//! same matrix only with trans 'N' and equal offsets.
template <typename T>
void pgeadd(char trans,
            int m,
            int n,
            const typename LaSame<T>::type& alpha,
            const T* A,
            int ia,
            int ja,
            const LaDesc& descA,
            const typename LaSame<T>::type& beta,
            T* C,
            int ic,
            int jc,
            const LaDesc& descC);

//! pgeadd on whole matrices (all offsets 1).
template <typename T>
void pgeadd(char trans,
            int m,
            int n,
            const typename LaSame<T>::type& alpha,
            const T* A,
            const LaDesc& descA,
            const typename LaSame<T>::type& beta,
            T* C,
            const LaDesc& descC);

//! A(i, i) += alpha for the leading n x n block.
template <typename T>
void pdam(int n, const typename LaSame<T>::type& alpha, T* A, const LaDesc& descA);

//! C = diag(x) * A (side 'L') or A * diag(x) (side 'R') on the leading
//! m x n blocks; x is real, in HOST memory and the same on every process
//! (m entries for 'L', n for 'R'). A and C have the same blocks on the same
//! grid; C may be A.
template <typename T>
void pdgmm(char side,
           int m,
           int n,
           const T* A,
           const LaDesc& descA,
           const typename GetTypeReal<T>::type* x,
           T* C,
           const LaDesc& descC);

//! B = op(A)^-1 * B (side 'L') or B * op(A)^-1 (side 'R') with the uplo
//! triangle of A (diag 'U' for a unit diagonal) on the leading blocks; B is
//! m x n. B's rows ('L') or columns ('R') are distributed like A's.
template <typename T>
void ptrtrs(char side,
            char uplo,
            char trans,
            char diag,
            int m,
            int n,
            const T* A,
            const LaDesc& descA,
            T* B,
            const LaDesc& descB);

//! LU factorization with partial pivoting of the leading m x n block of A
//! (PxGETRF). ipiv is in the backend's memory with descA.pivot_count()
//! entries (LaVector<int>); keep it for pgetrs. Returns info: 0, or i > 0
//! when U(i, i) is exactly zero.
template <typename T>
int pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv);

//! Solve op(A) X = B with the factors and pivots of pgetrf; B (n x nrhs)
//! becomes X.
template <typename T>
void pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B, const LaDesc& descB);

//! pgetrf + pgetrs: A becomes its LU factors and B (n x nrhs) becomes X
//! unless the returned info is not zero (B is then unchanged).
template <typename T>
int pgesv(int n, int nrhs, T* A, const LaDesc& descA, int* ipiv, T* B, const LaDesc& descB);

//! Cholesky factorization of the uplo triangle of the leading n x n block:
//! A = U^H U (uplo 'U') or L L^H ('L'). Returns info: 0, or i > 0 when the
//! leading minor of order i is not positive definite.
template <typename T>
int ppotrf(char uplo, int n, T* A, const LaDesc& descA);

//! Solve A X = B with the factor of ppotrf; B (n x nrhs) becomes X.
template <typename T>
void ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB);

//! ppotrf + ppotrs: A becomes its factor and B becomes X unless the returned
//! info is not zero (B is then unchanged).
template <typename T>
int pposv(char uplo, int n, int nrhs, T* A, const LaDesc& descA, T* B, const LaDesc& descB);

//! Reduce A x = lambda B x to standard form with the factor of ppotrf(uplo, B):
//! A = U^-H A U^-1 (uplo 'U') or L^-1 A L^-H ('L'). Reads the uplo triangle
//! of A; afterwards the uplo triangle holds the result and the other
//! triangle is unspecified. factor is not changed.
template <typename T>
void phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB);

//! The nev lowest eigenvalues and their eigenvectors of the Hermitian matrix
//! whose uplo triangle is the leading n x n block of A; A is destroyed. w
//! (host, n entries) gets them in ascending order in w[0, nev); the other
//! entries are unspecified (some kinds fill all n). Z (at least n x nev)
//! gets the eigenvectors. Z must not overlap A. Returns info.
template <typename T>
int pheevd(char uplo,
           int n,
           int nev,
           T* A,
           const LaDesc& descA,
           typename GetTypeReal<T>::type* w,
           T* Z,
           const LaDesc& descZ);

//! A x = lambda B x for Hermitian A and Hermitian positive-definite B, from
//! their uplo triangles. A is destroyed and B becomes its Cholesky factor
//! (as ppotrf). w (host, n entries) gets the nev lowest eigenvalues in
//! ascending order in w[0, nev), the other entries are unspecified; Z (at
//! least n x nev) gets their B-orthonormal eigenvectors. Returns info: 0,
//! n + i when the leading minor i of B is not positive definite, other
//! values when the eigensolver fails.
template <typename T>
int phegvd(char uplo,
           int n,
           int nev,
           T* A,
           const LaDesc& descA,
           T* B,
           const LaDesc& descB,
           typename GetTypeReal<T>::type* w,
           T* Z,
           const LaDesc& descZ);

//! Copy the m x n submatrix A(ia:, ja:) into B(ib:, jb:) when A and B are on
//! different grids, layouts or backends (Cpxgemr2d). Collective over ictxt,
//! a BLACS context that contains every process of both grids; a process
//! outside a grid passes a descriptor with context -1. Device blocks are
//! staged through host memory.
template <typename T>
void pgemr2d(int m,
             int n,
             const T* A,
             int ia,
             int ja,
             const LaDesc& descA,
             T* B,
             int ib,
             int jb,
             const LaDesc& descB,
             int ictxt);

} // namespace LaConnector
#endif // __MPI

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_CONNECTOR_H
