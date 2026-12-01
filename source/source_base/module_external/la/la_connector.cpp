#include "source_base/module_external/la/la_connector.h"

#ifdef __MPI
#include "source_base/module_external/la/la_backend_impl.h"
#include "source_base/module_external/la/la_kinds.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cstdlib>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

namespace ModuleBase
{
namespace LaConnector
{

namespace detail
{
void quit(const std::string& where, const std::exception& e)
{
    ModuleBase::WARNING_QUIT(where, e.what());
    std::abort(); // WARNING_QUIT does not return
}
} // namespace detail

namespace
{
// The kind that every descriptor of one call shares; throws when they mix
// backends, when a descriptor is not on its backend's grid, or when the kind
// is not built.
LaKind common_kind(const char* op, std::initializer_list<const LaDesc*> descs)
{
    const LaDesc& first = **descs.begin();
    const LaKind kind = first.kind();
    for (const LaDesc* d: descs)
    {
        // GEMM, additions and solves require one grid, including the native
        // path without a bound backend. Redistribution is handled separately.
        if (d->ictxt() != first.ictxt())
        {
            throw std::invalid_argument(std::string("LaConnector::") + op
                                        + ": the matrices of one call must share one BLACS grid");
        }
        if (d->kind() != kind || (kind != LaKind::native && d->backend != first.backend))
        {
            throw std::invalid_argument(std::string("LaConnector::") + op
                                        + ": the matrices of one call must share one backend");
        }
        if (d->backend != nullptr && d->backend->is_bound() && d->backend->ictxt() != d->ictxt())
        {
            throw std::invalid_argument(std::string("LaConnector::") + op
                                        + ": a descriptor is not on the BLACS grid of its backend");
        }
    }
    if (!la_kind_built(kind))
    {
        throw la_detail::unsupported(op, kind, "ABACUS is built without it");
    }
    return kind;
}

// value in upper case; throws unless it is one of the letters in allowed
// (upper case), in either case.
char check_letter(const char* op, const char* name, const char value, const char* allowed)
{
    const char upper = (value >= 'a' && value <= 'z') ? static_cast<char>(value - 'a' + 'A') : value;
    for (const char* c = allowed; *c != '\0'; ++c)
    {
        if (upper == *c)
        {
            return upper;
        }
    }
    std::string choices;
    for (const char* c = allowed; *c != '\0'; ++c)
    {
        choices += choices.empty() ? "" : ", ";
        choices += *c;
    }
    throw std::invalid_argument(std::string("LaConnector::") + op + ": " + name + " must be one of " + choices
                                + ", not '" + value + "'");
}

// True when two operands are the same local storage. A process without a
// local block may pass null (an empty std::vector) for every operand, and
// null pointers share no storage.
bool same_storage(const void* a, const void* b)
{
    return a != nullptr && a == b;
}

// Throws when an output is the same pointer as an input.
void check_distinct(const char* op, const void* out, const char* out_name, const void* in, const char* in_name)
{
    if (same_storage(out, in))
    {
        throw std::invalid_argument(std::string("LaConnector::") + op + ": " + out_name + " must not overlap "
                                    + in_name);
    }
}

bool is_n(const char trans)
{
    return trans == 'N' || trans == 'n';
}
} // namespace

// Run Kind<T>::op(args...) for the kind of the call.
#ifdef __DDLA
#define ABACUS_LA_DDLA_CASE(op, ...)                                                                                   \
    case LaKind::ddla_cpu:                                                                                             \
    case LaKind::ddla_gpu:                                                                                             \
        return LaDdla<T>::op(__VA_ARGS__);
#else
#define ABACUS_LA_DDLA_CASE(op, ...)
#endif
#if defined(__CUDA) || defined(__ROCM)
#define ABACUS_LA_GPU_CASE(op, ...)                                                                                    \
    case LaKind::gpu:                                                                                                  \
        return LaGpu<T>::op(__VA_ARGS__);
#else
#define ABACUS_LA_GPU_CASE(op, ...)
#endif
#define ABACUS_LA_DISPATCH(kind, op, ...)                                                                              \
    switch (kind)                                                                                                      \
    {                                                                                                                  \
    case LaKind::native:                                                                                               \
        return LaNative<T>::op(__VA_ARGS__);                                                                           \
        ABACUS_LA_DDLA_CASE(op, __VA_ARGS__)                                                                           \
        ABACUS_LA_GPU_CASE(op, __VA_ARGS__)                                                                            \
    default:                                                                                                           \
        break;                                                                                                         \
    }                                                                                                                  \
    throw la_detail::unsupported(#op, kind, "ABACUS is built without it");

void synchronize(const LaDesc& desc)
{
    la_detail::synchronize(desc.backend, desc.kind());
}

template <typename T>
void zero(T* A, const LaDesc& descA)
{
    const LaKind kind = common_kind("zero", {&descA});
    la_detail::fill_zero(descA.backend, kind, A, descA.local_size() * sizeof(T));
}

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
           const LaDesc& descC)
{
    const LaKind kind = common_kind("pgemm", {&descA, &descB, &descC});
    transa = check_letter("pgemm", "transa", transa, "NTC");
    transb = check_letter("pgemm", "transb", transb, "NTC");
    check_distinct("pgemm", C, "C", A, "A");
    check_distinct("pgemm", C, "C", B, "B");
    ABACUS_LA_DISPATCH(kind, pgemm, transa, transb, m, n, k, alpha, A, ia, ja, descA, B, ib, jb, descB, beta, C, ic, jc,
                       descC)
}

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
           const LaDesc& descC)
{
    pgemm<T>(transa, transb, m, n, k, alpha, A, 1, 1, descA, B, 1, 1, descB, beta, C, 1, 1, descC);
}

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
            const LaDesc& descC)
{
    const LaKind kind = common_kind("pgeadd", {&descA, &descC});
    trans = check_letter("pgeadd", "trans", trans, "NTC");
    if (same_storage(A, C) && !(is_n(trans) && ia == ic && ja == jc))
    {
        throw std::invalid_argument("LaConnector::pgeadd: C may be A only with trans 'N' and equal offsets");
    }
    ABACUS_LA_DISPATCH(kind, pgeadd, trans, m, n, alpha, A, ia, ja, descA, beta, C, ic, jc, descC)
}

template <typename T>
void pgeadd(char trans,
            int m,
            int n,
            const typename LaSame<T>::type& alpha,
            const T* A,
            const LaDesc& descA,
            const typename LaSame<T>::type& beta,
            T* C,
            const LaDesc& descC)
{
    pgeadd<T>(trans, m, n, alpha, A, 1, 1, descA, beta, C, 1, 1, descC);
}

template <typename T>
void pdam(int n, const typename LaSame<T>::type& alpha, T* A, const LaDesc& descA)
{
    const LaKind kind = common_kind("pdam", {&descA});
    ABACUS_LA_DISPATCH(kind, pdam, n, alpha, A, descA)
}

template <typename T>
void pdgmm(char side,
           int m,
           int n,
           const T* A,
           const LaDesc& descA,
           const typename GetTypeReal<T>::type* x,
           T* C,
           const LaDesc& descC)
{
    const LaKind kind = common_kind("pdgmm", {&descA, &descC});
    side = check_letter("pdgmm", "side", side, "LR");
    ABACUS_LA_DISPATCH(kind, pdgmm, side, m, n, A, descA, x, C, descC)
}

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
            const LaDesc& descB)
{
    const LaKind kind = common_kind("ptrtrs", {&descA, &descB});
    side = check_letter("ptrtrs", "side", side, "LR");
    uplo = check_letter("ptrtrs", "uplo", uplo, "UL");
    trans = check_letter("ptrtrs", "trans", trans, "NTC");
    diag = check_letter("ptrtrs", "diag", diag, "UN");
    check_distinct("ptrtrs", B, "B", A, "A");
    ABACUS_LA_DISPATCH(kind, ptrtrs, side, uplo, trans, diag, m, n, A, descA, B, descB)
}

template <typename T>
int pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv)
{
    const LaKind kind = common_kind("pgetrf", {&descA});
    ABACUS_LA_DISPATCH(kind, pgetrf, m, n, A, descA, ipiv)
}

template <typename T>
void pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B, const LaDesc& descB)
{
    const LaKind kind = common_kind("pgetrs", {&descA, &descB});
    trans = check_letter("pgetrs", "trans", trans, "NTC");
    check_distinct("pgetrs", B, "B", A, "A");
    ABACUS_LA_DISPATCH(kind, pgetrs, trans, n, nrhs, A, descA, ipiv, B, descB)
}

template <typename T>
int pgesv(int n, int nrhs, T* A, const LaDesc& descA, int* ipiv, T* B, const LaDesc& descB)
{
    common_kind("pgesv", {&descA, &descB});
    check_distinct("pgesv", B, "B", A, "A");
    const int info = pgetrf<T>(n, n, A, descA, ipiv);
    if (info == 0)
    {
        pgetrs<T>('N', n, nrhs, A, descA, ipiv, B, descB);
    }
    return info;
}

template <typename T>
int ppotrf(char uplo, int n, T* A, const LaDesc& descA)
{
    const LaKind kind = common_kind("ppotrf", {&descA});
    uplo = check_letter("ppotrf", "uplo", uplo, "UL");
    ABACUS_LA_DISPATCH(kind, ppotrf, uplo, n, A, descA)
}

template <typename T>
void ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB)
{
    const LaKind kind = common_kind("ppotrs", {&descA, &descB});
    uplo = check_letter("ppotrs", "uplo", uplo, "UL");
    check_distinct("ppotrs", B, "B", A, "A");
    ABACUS_LA_DISPATCH(kind, ppotrs, uplo, n, nrhs, A, descA, B, descB)
}

template <typename T>
int pposv(char uplo, int n, int nrhs, T* A, const LaDesc& descA, T* B, const LaDesc& descB)
{
    common_kind("pposv", {&descA, &descB});
    uplo = check_letter("pposv", "uplo", uplo, "UL");
    check_distinct("pposv", B, "B", A, "A");
    const int info = ppotrf<T>(uplo, n, A, descA);
    if (info == 0)
    {
        ppotrs<T>(uplo, n, nrhs, A, descA, B, descB);
    }
    return info;
}

template <typename T>
void phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB)
{
    const LaKind kind = common_kind("phegst", {&descA, &descB});
    uplo = check_letter("phegst", "uplo", uplo, "UL");
    check_distinct("phegst", A, "A", factor, "the factor");
    ABACUS_LA_DISPATCH(kind, phegst, uplo, n, A, descA, factor, descB)
}

template <typename T>
int pheevd(char uplo,
           int n,
           int nev,
           T* A,
           const LaDesc& descA,
           typename GetTypeReal<T>::type* w,
           T* Z,
           const LaDesc& descZ)
{
    if (nev < 0 || nev > n)
    {
        throw std::invalid_argument("LaConnector::pheevd: nev must be in [0, n]");
    }
    const LaKind kind = common_kind("pheevd", {&descA, &descZ});
    uplo = check_letter("pheevd", "uplo", uplo, "UL");
    check_distinct("pheevd", Z, "Z", A, "A");
    ABACUS_LA_DISPATCH(kind, pheevd, uplo, n, nev, A, descA, w, Z, descZ)
}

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
           const LaDesc& descZ)
{
    if (nev < 0 || nev > n)
    {
        throw std::invalid_argument("LaConnector::phegvd: nev must be in [0, n]");
    }
    const LaKind kind = common_kind("phegvd", {&descA, &descB, &descZ});
    uplo = check_letter("phegvd", "uplo", uplo, "UL");
    check_distinct("phegvd", B, "B", A, "A");
    check_distinct("phegvd", Z, "Z", A, "A");
    check_distinct("phegvd", Z, "Z", B, "B");
    ABACUS_LA_DISPATCH(kind, phegvd, uplo, n, nev, A, descA, B, descB, w, Z, descZ)
}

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
             int ictxt)
{
    // Cpxgemr2d works on host blocks: device blocks go through host copies.
    const std::size_t a_size = descA.local_size();
    const std::size_t b_size = descB.local_size();
    std::vector<T> a_host;
    std::vector<T> b_host;
    T* a = const_cast<T*>(A);
    T* b = B;
    if (descA.on_device() && a_size > 0)
    {
        a_host.resize(a_size);
        la_detail::copy_to_host(descA.backend, descA.kind(), a_host.data(), A, a_size * sizeof(T));
        a = a_host.data();
    }
    if (descB.on_device() && b_size > 0)
    {
        // B is read too: Cpxgemr2d writes only the submatrix.
        b_host.resize(b_size);
        la_detail::copy_to_host(descB.backend, descB.kind(), b_host.data(), B, b_size * sizeof(T));
        b = b_host.data();
    }
    int desc_a[9];
    int desc_b[9];
    std::copy(descA.desc, descA.desc + 9, desc_a);
    std::copy(descB.desc, descB.desc + 9, desc_b);
    Cpxgemr2d(m, n, a, ia, ja, desc_a, b, ib, jb, desc_b, ictxt);
    if (descB.on_device() && b_size > 0)
    {
        la_detail::copy_from_host(descB.backend, descB.kind(), B, b_host.data(), b_size * sizeof(T));
    }
}

#undef ABACUS_LA_DISPATCH
#undef ABACUS_LA_DDLA_CASE
#undef ABACUS_LA_GPU_CASE

#define ABACUS_LA_INSTANTIATE(T)                                                                                       \
    template void zero<T>(T*, const LaDesc&);                                                                          \
    template void pgemm<T>(char, char, int, int, int, const T&, const T*, int, int, const LaDesc&, const T*, int, int, \
                           const LaDesc&, const T&, T*, int, int, const LaDesc&);                                      \
    template void pgemm<T>(char, char, int, int, int, const T&, const T*, const LaDesc&, const T*, const LaDesc&,      \
                           const T&, T*, const LaDesc&);                                                               \
    template void pgeadd<T>(char, int, int, const T&, const T*, int, int, const LaDesc&, const T&, T*, int, int,       \
                            const LaDesc&);                                                                            \
    template void pgeadd<T>(char, int, int, const T&, const T*, const LaDesc&, const T&, T*, const LaDesc&);           \
    template void pdam<T>(int, const T&, T*, const LaDesc&);                                                           \
    template void pdgmm<T>(char, int, int, const T*, const LaDesc&, const GetTypeReal<T>::type*, T*, const LaDesc&);   \
    template void ptrtrs<T>(char, char, char, char, int, int, const T*, const LaDesc&, T*, const LaDesc&);             \
    template int pgetrf<T>(int, int, T*, const LaDesc&, int*);                                                         \
    template void pgetrs<T>(char, int, int, const T*, const LaDesc&, const int*, T*, const LaDesc&);                   \
    template int pgesv<T>(int, int, T*, const LaDesc&, int*, T*, const LaDesc&);                                       \
    template int ppotrf<T>(char, int, T*, const LaDesc&);                                                              \
    template void ppotrs<T>(char, int, int, const T*, const LaDesc&, T*, const LaDesc&);                               \
    template int pposv<T>(char, int, int, T*, const LaDesc&, T*, const LaDesc&);                                       \
    template void phegst<T>(char, int, T*, const LaDesc&, const T*, const LaDesc&);                                    \
    template int pheevd<T>(char, int, int, T*, const LaDesc&, GetTypeReal<T>::type*, T*, const LaDesc&);               \
    template int phegvd<T>(char, int, int, T*, const LaDesc&, T*, const LaDesc&, GetTypeReal<T>::type*, T*,            \
                           const LaDesc&);                                                                             \
    template void pgemr2d<T>(int, int, const T*, int, int, const LaDesc&, T*, int, int, const LaDesc&, int);

ABACUS_LA_INSTANTIATE(double)
ABACUS_LA_INSTANTIATE(std::complex<double>)

#undef ABACUS_LA_INSTANTIATE

} // namespace LaConnector
} // namespace ModuleBase

#endif // __MPI
