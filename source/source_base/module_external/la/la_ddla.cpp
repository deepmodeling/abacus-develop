// LaConnector kinds ddla_cpu and ddla_gpu: LibDDLA with the backend's handle.

#include "source_base/module_external/la/la_kinds.h"

#if defined(__MPI) && defined(__DDLA)
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/la/la_backend_impl.h"
#include "source_base/module_external/scalapack_connector.h"

#include <ddla/ddla.h>

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace ModuleBase
{

namespace
{
const ddla::DdlaHandle_t& handle_of(const LaDesc& desc)
{
    return desc.backend->impl().ddla_context().handle();
}

// Descriptor of a whole rows x cols matrix with the blocks and the grid of
// desc, its first block on process (0, 0); returns its local element count.
std::size_t whole_desc(const int* desc, const int rows, const int cols, int* out)
{
    int nprow = 0;
    int npcol = 0;
    int myrow = 0;
    int mycol = 0;
    Cblacs_gridinfo(desc[1], &nprow, &npcol, &myrow, &mycol);
    const int zero = 0;
    const int nrloc = numroc_(&rows, &desc[4], &myrow, &zero, &nprow);
    const int ncloc = numroc_(&cols, &desc[5], &mycol, &zero, &npcol);
    const int whole[9] = {1, desc[1], rows, cols, desc[4], desc[5], 0, 0, std::max(nrloc, 1)};
    std::copy(whole, whole + 9, out);
    return static_cast<std::size_t>(std::max(nrloc, 1)) * static_cast<std::size_t>(std::max(ncloc, 1));
}

// A whole-matrix copy of an operand with an offset: its descriptor, its local
// element count and its place in the backend workspace.
struct Piece
{
    int desc[9];
    std::size_t count = 0;
    std::size_t offset = 0;
};

// sub = A(ia:, ja:), the whole matrix of desc_sub (count local elements).
template <typename T>
void extract(const LaDesc& from, const T* A, const int ia, const int ja, T* sub, const Piece& piece)
{
    const T one(1.0);
    const T zero(0.0);
    // The workspace is not initialized: zero it, as beta * sub is formed.
    la_detail::fill_zero(from.backend, from.kind(), sub, piece.count * sizeof(T));
    ddla::pgeadd(handle_of(from), 'N', 'N', piece.desc[2], piece.desc[3], one, A, ia, ja, from.desc, zero, sub, 1, 1,
                 piece.desc, sub, 1, 1, piece.desc);
}
} // namespace

template <typename T>
void LaDdla<T>::pgemm(char transa, char transb, int m, int n, int k, const T& alpha, const T* A, int ia, int ja,
                      const LaDesc& descA, const T* B, int ib, int jb, const LaDesc& descB, const T& beta, T* C,
                      int ic, int jc, const LaDesc& descC)
{
    if (m == 0 || n == 0)
    {
        return;
    }
    const ddla::DdlaHandle_t& handle = handle_of(descC);
    // LibDDLA multiplies whole matrices: operands with an offset are first
    // copied into whole matrices in the backend workspace, and a product for
    // C with an offset is added into C afterwards.
    const bool no_trans_a = (transa == 'N' || transa == 'n');
    const bool no_trans_b = (transb == 'N' || transb == 'n');
    const bool sub_a = (ia != 1 || ja != 1) && k > 0;
    const bool sub_b = (ib != 1 || jb != 1) && k > 0;
    const bool sub_c = (ic != 1 || jc != 1);
    Piece pa;
    Piece pb;
    Piece pc;
    std::size_t bytes = 0;
    if (sub_a)
    {
        pa.count = whole_desc(descA.desc, no_trans_a ? m : k, no_trans_a ? k : m, pa.desc);
        pa.offset = bytes;
        bytes += la_detail::aligned(pa.count * sizeof(T));
    }
    if (sub_b)
    {
        pb.count = whole_desc(descB.desc, no_trans_b ? k : n, no_trans_b ? n : k, pb.desc);
        pb.offset = bytes;
        bytes += la_detail::aligned(pb.count * sizeof(T));
    }
    if (sub_c)
    {
        pc.count = whole_desc(descC.desc, m, n, pc.desc);
        pc.offset = bytes;
        bytes += la_detail::aligned(pc.count * sizeof(T));
    }
    char* work = static_cast<char*>(la_detail::workspace(descC.backend, bytes));

    const T* a = A;
    const int* da = descA.desc;
    if (sub_a)
    {
        T* sub = reinterpret_cast<T*>(work + pa.offset);
        extract(descA, A, ia, ja, sub, pa);
        a = sub;
        da = pa.desc;
    }
    const T* b = B;
    const int* db = descB.desc;
    if (sub_b)
    {
        T* sub = reinterpret_cast<T*>(work + pb.offset);
        extract(descB, B, ib, jb, sub, pb);
        b = sub;
        db = pb.desc;
    }
    if (!sub_c)
    {
        ddla::pgemm(handle, transa, transb, m, n, k, alpha, a, da, b, db, beta, C, descC.desc);
        return;
    }
    // product = alpha * op(A) op(B), then C(ic:, jc:) = product + beta * C(ic:, jc:).
    T* product = reinterpret_cast<T*>(work + pc.offset);
    const T one(1.0);
    const T zero(0.0);
    la_detail::fill_zero(descC.backend, descC.kind(), product, pc.count * sizeof(T));
    ddla::pgemm(handle, transa, transb, m, n, k, alpha, a, da, b, db, zero, product, pc.desc);
    ddla::pgeadd(handle, 'N', 'N', m, n, one, product, 1, 1, pc.desc, beta, C, ic, jc, descC.desc, C, ic, jc,
                 descC.desc);
}

template <typename T>
void LaDdla<T>::pgeadd(char trans, int m, int n, const T& alpha, const T* A, int ia, int ja, const LaDesc& descA,
                       const T& beta, T* C, int ic, int jc, const LaDesc& descC)
{
    // LibDDLA computes C = alpha * op(A) + beta * op(B); B = C gives PxGEADD.
    ddla::pgeadd(handle_of(descC), trans, 'N', m, n, alpha, A, ia, ja, descA.desc, beta, C, ic, jc, descC.desc, C, ic,
                 jc, descC.desc);
}

template <typename T>
void LaDdla<T>::pdam(int n, const T& alpha, T* A, const LaDesc& descA)
{
    ddla::pdam(handle_of(descA), alpha, A, descA.desc, n);
}

template <typename T>
void LaDdla<T>::pdgmm(char side, int m, int n, const T* A, const LaDesc& descA, const Real* x, T* C,
                      const LaDesc& descC)
{
    const ddla::DdlaHandle_t& handle = handle_of(descC);
    const bool left = (side == 'L' || side == 'l');
    const std::size_t length = static_cast<std::size_t>(left ? m : n);
    Real* diagonal = static_cast<Real*>(la_detail::workspace(descC.backend, std::max<std::size_t>(length, 1) * sizeof(Real)));
    if (length > 0)
    {
        // x is pageable host memory that the caller may change right after.
        la_detail::copy_from_host(descC.backend, descC.kind(), diagonal, x, length * sizeof(Real));
    }
    ddla::pdgmm(handle, side, m, n, A, descA.desc, diagonal, 1, C, descC.desc);
}

template <typename T>
void LaDdla<T>::ptrtrs(char side, char uplo, char trans, char diag, int m, int n, const T* A, const LaDesc& descA,
                       T* B, const LaDesc& descB)
{
    // The public ptrtrs takes a mutable A, which it only reads.
    ddla::ptrtrs(handle_of(descB), side, uplo, trans, diag, m, n, const_cast<T*>(A), descA.desc, B, descB.desc);
}

template <typename T>
int LaDdla<T>::pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv)
{
    int info = 0;
    ddla::pgetrf(handle_of(descA), m, n, A, 1, 1, descA.desc, ipiv, info);
    return info;
}

template <typename T>
void LaDdla<T>::pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B,
                       const LaDesc& descB)
{
    // The public pgetrs takes mutable factors, which it only reads.
    ddla::pgetrs(handle_of(descB), 'L', trans, n, nrhs, const_cast<T*>(A), descA.desc, ipiv, B, descB.desc);
}

template <typename T>
int LaDdla<T>::ppotrf(char uplo, int n, T* A, const LaDesc& descA)
{
    int info = 0;
    ddla::ppotrf(handle_of(descA), uplo, n, A, 1, 1, descA.desc, info);
    return info;
}

template <typename T>
void LaDdla<T>::ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB)
{
    ddla::ppotrs(handle_of(descB), 'L', uplo, 'N', n, nrhs, A, descA.desc, B, descB.desc);
}

template <typename T>
void LaDdla<T>::phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB)
{
    ddla::phegst(handle_of(descA), uplo, n, A, descA.desc, factor, descB.desc);
}

template <typename T>
int LaDdla<T>::pheevd(char uplo, int n, int nev, T* A, const LaDesc& descA, Real* w, T* Z, const LaDesc& descZ)
{
    int info = 0;
    ddla::pheevd(handle_of(descA), 'V', uplo, n, nev, A, descA.desc, w, Z, descZ.desc, info);
    return info;
}

template <typename T>
int LaDdla<T>::phegvd(char uplo, int n, int nev, T* A, const LaDesc& descA, T* B, const LaDesc& descB, Real* w, T* Z,
                      const LaDesc& descZ)
{
    int info = 0;
    ddla::phegvd(handle_of(descA), 'V', uplo, n, nev, A, descA.desc, B, descB.desc, w, Z, descZ.desc, info);
    return info;
}

template struct LaDdla<double>;
template struct LaDdla<std::complex<double>>;

} // namespace ModuleBase

#endif // __MPI && __DDLA
