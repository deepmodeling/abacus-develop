#include "source_base/module_external/ddla_linalg.h"
#include "source_base/module_external/la/la_connector.h"
#include "source_base/block_cyclic_distribution.h"
#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#endif
#include <algorithm>
#include <complex>
#include <memory>
#include <stdexcept>
#include <utility>

namespace ModuleBase
{
namespace ddla_linalg
{
const DdlaContext* gpu_backend(const DdlaContext* ddla)
{
#ifdef __DDLA
    if (ddla != nullptr && ddla->on_gpu())
    {
        return ddla;
    }
#else
    (void)ddla;
#endif
    return nullptr;
}

const DdlaContext* bound_backend(const DdlaContext* ddla, const BlockCyclicDistribution& dist)
{
#ifdef __DDLA
    if (ddla != nullptr && ddla->is_bound() && ddla->ictxt() == dist.ictxt())
    {
        return ddla;
    }
#else
    (void)ddla;
    (void)dist;
#endif
    return nullptr;
}


#ifdef __MPI
// Compatibility storage only: backend selection, allocations and numerical
// operations belong to the unified LA layer.
template <typename T> struct ResidentMatrix<T>::Impl
{
    const DdlaContext* context;
    LaBackend backend;
    std::unique_ptr<LaHostMatrix<T>> storage;
    Impl(const DdlaContext* ctx, const T* input, T* output, const int* desc, bool copy_in, int mode)
        : context(ctx), backend(ctx)
    {
        if (ctx != nullptr && !backend.is_bound())
        { throw std::invalid_argument("ResidentMatrix requires a bound context"); }
        const LaDesc matrix_desc(desc, &backend);
        if (mode == 0) { storage.reset(new LaHostMatrix<T>(matrix_desc, input)); }
        else if (mode == 1) { storage.reset(new LaHostMatrix<T>(matrix_desc, output, copy_in)); }
        else if (mode == 2) { storage.reset(new LaHostMatrix<T>(matrix_desc)); }
        else
        {
            storage.reset(new LaHostMatrix<T>(LaHostMatrix<T>::from_backend(matrix_desc, output)));
        }
    }
};
template <typename T>
ResidentMatrix<T>::ResidentMatrix(const DdlaContext* c, const T* input, const int* d)
{ impl_.reset(new Impl(c, input, nullptr, d, true, 0)); }
template <typename T>
ResidentMatrix<T>::ResidentMatrix(const DdlaContext* c, T* output, const int* d, bool copy)
{ impl_.reset(new Impl(c, output, output, d, copy, 1)); }
template <typename T>
ResidentMatrix<T>::ResidentMatrix(const DdlaContext* c, const int* d)
{ impl_.reset(new Impl(c, nullptr, nullptr, d, false, 2)); }
template <typename T>
ResidentMatrix<T>::ResidentMatrix(const DdlaContext* c, BackendView<T> v, const int* d)
{ impl_.reset(new Impl(c, v.data, v.data, d, false, 3)); }
template <typename T> ResidentMatrix<T>::~ResidentMatrix() = default;
template <typename T> ResidentMatrix<T>::ResidentMatrix(ResidentMatrix&&) noexcept = default;
template <typename T> ResidentMatrix<T>& ResidentMatrix<T>::operator=(ResidentMatrix&&) noexcept = default;
template <typename T> const DdlaContext* ResidentMatrix<T>::context() const { return impl_->context; }
template <typename T> const int* ResidentMatrix<T>::desc() const { return impl_->storage->desc().desc; }
template <typename T> const T* ResidentMatrix<T>::data() const
{
    const LaHostMatrix<T>& storage = *impl_->storage;
    return storage.data();
}
template <typename T> T* ResidentMatrix<T>::data() { return impl_->storage->data(); }
template <typename T> void ResidentMatrix<T>::refresh(const T* input) { impl_->storage->refresh(input); }
template <typename T> void ResidentMatrix<T>::copy_to_host(T* output) const { impl_->storage->copy_to_host(output); }

template <typename T>
ResidentMatrix<T> input_block(const DdlaContext* ctx, const T* input, const int* desc, bool stage)
{
    if (stage) { return ResidentMatrix<T>(ctx, input, desc); }
    return ResidentMatrix<T>(ctx, BackendView<T>{const_cast<T*>(input)}, desc);
}
template <typename T>
ResidentMatrix<T> output_block(const DdlaContext* ctx, T* output, const int* desc, bool copy, bool stage)
{
    if (stage) { return ResidentMatrix<T>(ctx, output, desc, copy); }
    return ResidentMatrix<T>(ctx, BackendView<T>{output}, desc);
}
template <typename T>
void gemm_impl(const DdlaContext* ctx, char ta, char tb, int m, int n, int k,
    const typename Scalar<T>::type& alpha, const T* A, int ia, int ja, const int* da,
    const T* B, int ib, int jb, const int* db, const typename Scalar<T>::type& beta,
    T* C, int ic, int jc, const int* dc, bool stage)
{
    if (m == 0 || n == 0) { return; }
    LaBackend backend(ctx);
    const LaDesc a_desc(da, &backend);
    const LaDesc b_desc(db, &backend);
    const LaDesc c_desc(dc, &backend);
    const ResidentMatrix<T> a = k == 0 ? ResidentMatrix<T>(ctx, da) : input_block(ctx, A, da, stage);
    const ResidentMatrix<T> b = k == 0 ? ResidentMatrix<T>(ctx, db) : input_block(ctx, B, db, stage);
    const bool read_c = beta != T(0) || ic != 1 || jc != 1 || m != dc[2] || n != dc[3];
    ResidentMatrix<T> c = output_block(ctx, C, dc, read_c, stage);
    LaConnector::pgemm(ta, tb, m, n, k, alpha, a.data(), ia, ja, a_desc,
                      b.data(), ib, jb, b_desc, beta, c.data(), ic, jc, c_desc);
    if (stage) { c.copy_to_host(C); }
}
template <typename T>
void gemm_impl(const DdlaContext* c, char ta, char tb, int m, int n, int k,
    const typename Scalar<T>::type& alpha, const T* A, const int* da, const T* B, const int* db,
    const typename Scalar<T>::type& beta, T* C, const int* dc, bool stage)
{ gemm_impl(c, ta, tb, m, n, k, alpha, A, 1, 1, da, B, 1, 1, db, beta, C, 1, 1, dc, stage); }
template <typename T>
void geadd_impl(const DdlaContext* ctx, char trans, int m, int n, const typename Scalar<T>::type& alpha,
    const T* A, const int* da, const typename Scalar<T>::type& beta, T* C, const int* dc, bool stage)
{
    LaBackend backend(ctx);
    const LaDesc a_desc(da, &backend);
    const LaDesc c_desc(dc, &backend);
    const ResidentMatrix<T> a = input_block(ctx, A, da, stage);
    ResidentMatrix<T> c = output_block(ctx, C, dc, true, stage);
    LaConnector::pgeadd(trans, m, n, alpha, a.data(), a_desc, beta, c.data(), c_desc);
    if (stage) { c.copy_to_host(C); }
}
template <typename T>
int gesv_impl(const DdlaContext* ctx, int n, int nrhs, T* A, const int* da, T* B, const int* db, bool stage)
{
    if (n == 0) { return 0; }
    LaBackend backend(ctx);
    const LaDesc a_desc(da, &backend);
    const LaDesc b_desc(db, &backend);
    ResidentMatrix<T> a = output_block(ctx, A, da, true, stage);
    ResidentMatrix<T> b = output_block(ctx, B, db, true, stage);
    LaVector<int> pivots(&backend, a_desc.pivot_count());
    const int info = LaConnector::pgesv(n, nrhs, a.data(), a_desc, pivots.data(), b.data(), b_desc);
    if (stage && info == 0) { b.copy_to_host(B); }
    return info;
}
template <typename T>
int posv_impl(const DdlaContext* ctx, char uplo, int n, int nrhs, T* A, const int* da, T* B, const int* db, bool stage)
{
    if (n == 0) { return 0; }
    LaBackend backend(ctx);
    const LaDesc a_desc(da, &backend);
    const LaDesc b_desc(db, &backend);
    ResidentMatrix<T> a = output_block(ctx, A, da, true, stage);
    ResidentMatrix<T> b = output_block(ctx, B, db, true, stage);
    const int info = LaConnector::pposv(uplo, n, nrhs, a.data(), a_desc, b.data(), b_desc);
    if (stage && info == 0) { b.copy_to_host(B); }
    return info;
}
template <typename T>
void tran(const DdlaContext* ctx, char trans, int m, int n, const typename Scalar<T>::type& alpha,
          const T* A, const int* da, const typename Scalar<T>::type& beta, T* C, const int* dc)
{
    if (trans != 'T' && trans != 'C') { throw std::invalid_argument("tran requires T or C"); }
    geadd_impl(ctx, trans, m, n, alpha, A, da, beta, C, dc, true);
}
template <typename T>
void gemm(const DdlaContext* ddla,
          const char transa,
          const char transb,
          const int m,
          const int n,
          const int k,
          const typename Scalar<T>::type& alpha,
          const T* A,
          const int* descA,
          const T* B,
          const int* descB,
          const typename Scalar<T>::type& beta,
          T* C,
          const int* descC)
{
    gemm_impl(ddla, transa, transb, m, n, k, alpha, A, descA, B, descB, beta, C, descC, true);
}

template <typename T>
void gemm(const DdlaContext* ddla,
          const char transa,
          const char transb,
          const int m,
          const int n,
          const int k,
          const typename Scalar<T>::type& alpha,
          const T* A,
          const int ia,
          const int ja,
          const int* descA,
          const T* B,
          const int ib,
          const int jb,
          const int* descB,
          const typename Scalar<T>::type& beta,
          T* C,
          const int ic,
          const int jc,
          const int* descC)
{
    gemm_impl(ddla, transa, transb, m, n, k, alpha, A, ia, ja, descA, B, ib, jb, descB, beta, C, ic, jc, descC, true);
}

template <typename T>
int gesv(const DdlaContext* ddla, const int n, const int nrhs, T* A, const int* descA, T* B, const int* descB)
{
    return gesv_impl(ddla, n, nrhs, A, descA, B, descB, true);
}

template <typename T>
int posv(const DdlaContext* ddla,
         const char uplo,
         const int n,
         const int nrhs,
         T* A,
         const int* descA,
         T* B,
         const int* descB)
{
    return posv_impl(ddla, uplo, n, nrhs, A, descA, B, descB, true);
}

template <typename T>
void geadd(const DdlaContext* ddla,
           const char trans,
           const int m,
           const int n,
           const typename Scalar<T>::type& alpha,
           const T* A,
           const int* descA,
           const typename Scalar<T>::type& beta,
           T* C,
           const int* descC)
{
    geadd_impl(ddla, trans, m, n, alpha, A, descA, beta, C, descC, true);
}

template <typename T>
void same_context(const ResidentMatrix<T>& A, const ResidentMatrix<T>& B)
{
    if (A.context() != B.context())
    {
        throw std::invalid_argument("Resident matrices must share one numerical backend context");
    }
}


template <typename T> struct ResidentLU<T>::Impl
{
    ResidentMatrix<T>& matrix;
    std::unique_ptr<LaBackend> backend;
    std::unique_ptr<LaVector<int>> pivots;
    int status = 0;
    explicit Impl(ResidentMatrix<T>& input) : matrix(input)
    {
        backend.reset(new LaBackend(input.context()));
        const LaDesc desc(input.desc(), backend.get());
        pivots.reset(new LaVector<int>(backend.get(), desc.pivot_count()));
        status = LaConnector::pgetrf(desc.m(), desc.m(), input.data(), desc, pivots->data());
    }
};
template <typename T> ResidentLU<T>::ResidentLU(ResidentMatrix<T>& matrix) { impl_.reset(new Impl(matrix)); }
template <typename T> ResidentLU<T>::~ResidentLU() = default;
template <typename T> int ResidentLU<T>::info() const { return impl_->status; }
template <typename T> void ResidentLU<T>::copy_pivots_to_host(std::vector<int>& pivots) const
{
    pivots.resize(impl_->pivots->size());
    impl_->pivots->download(pivots.data());
}
template <typename T> void ResidentLU<T>::solve(char side, int nrhs, ResidentMatrix<T>& rhs) const
{
    same_context(impl_->matrix, rhs);
    if (impl_->status != 0) { throw std::runtime_error("Cannot solve with singular resident LU"); }
    ResidentMatrix<T>& matrix = impl_->matrix;
    const int n = matrix.desc()[2];
    const LaDesc a_desc(matrix.desc(), impl_->backend.get());
    const LaDesc b_desc(rhs.desc(), impl_->backend.get());
    if (side == 'L' || side == 'l')
    {
        LaConnector::pgetrs('N', n, nrhs, matrix.data(), a_desc, impl_->pivots->data(), rhs.data(), b_desc);
    }
    else if (side == 'R' || side == 'r')
    {
        // X*A=B is A^T*X^T=B^T, including complex nonconjugate transpose.
        BlockCyclicDistribution transpose_grid;
        transpose_grid.set(n, nrhs, a_desc.mb(), a_desc.ictxt());
        const LaDesc temporary_desc(transpose_grid.desc(), impl_->backend.get());
        LaMatrix<T> temporary(temporary_desc);
        const T one(1);
        const T zero(0);
        LaConnector::pgeadd('T', n, nrhs, one, rhs.data(), b_desc, zero, temporary.data(), temporary_desc);
        LaConnector::pgetrs('T', n, nrhs, matrix.data(), a_desc, impl_->pivots->data(), temporary.data(), temporary_desc);
        LaConnector::pgeadd('T', nrhs, n, one, temporary.data(), temporary_desc, zero, rhs.data(), b_desc);
    }
    else { throw std::invalid_argument("ResidentLU side must be L or R"); }
}
template <typename T>
void gemm(char ta, char tb, int m, int n, int k, const typename Scalar<T>::type& alpha,
          const ResidentMatrix<T>& A, const ResidentMatrix<T>& B,
          const typename Scalar<T>::type& beta, ResidentMatrix<T>& C)
{
    same_context(A, B);
    same_context(A, C);
    gemm_impl(A.context(), ta, tb, m, n, k, alpha, A.data(), A.desc(), B.data(), B.desc(), beta, C.data(), C.desc(), false);
}
template <typename T>
void gemm(char ta, char tb, int m, int n, int k, const typename Scalar<T>::type& alpha,
          const ResidentMatrix<T>& A, int ia, int ja, const ResidentMatrix<T>& B, int ib, int jb,
          const typename Scalar<T>::type& beta, ResidentMatrix<T>& C, int ic, int jc)
{
    same_context(A, B);
    same_context(A, C);
    gemm_impl(A.context(), ta, tb, m, n, k, alpha, A.data(), ia, ja, A.desc(), B.data(), ib, jb, B.desc(), beta,
              C.data(), ic, jc, C.desc(), false);
}
template <typename T>
void geadd(char trans, int m, int n, const typename Scalar<T>::type& alpha,
           const ResidentMatrix<T>& A, const typename Scalar<T>::type& beta, ResidentMatrix<T>& C)
{
    same_context(A, C);
    geadd_impl(A.context(), trans, m, n, alpha, A.data(), A.desc(), beta, C.data(), C.desc(), false);
}
template <typename T>
int gesv(int n, int nrhs, ResidentMatrix<T>& A, ResidentMatrix<T>& B)
{
    same_context(A, B);
    return gesv_impl(A.context(), n, nrhs, A.data(), A.desc(), B.data(), B.desc(), false);
}
template <typename T>
int posv(char uplo, int n, int nrhs, ResidentMatrix<T>& A, ResidentMatrix<T>& B)
{
    same_context(A, B);
    return posv_impl(A.context(), uplo, n, nrhs, A.data(), A.desc(), B.data(), B.desc(), false);
}

template void gemm<double>(const DdlaContext*, char, char, int, int, int, const double&, const double*, const int*,
                           const double*, const int*, const double&, double*, const int*);
template void gemm<std::complex<double>>(const DdlaContext*, char, char, int, int, int, const std::complex<double>&,
                                         const std::complex<double>*, const int*, const std::complex<double>*,
                                         const int*, const std::complex<double>&, std::complex<double>*, const int*);
template void gemm<double>(const DdlaContext*, char, char, int, int, int, const double&, const double*, int, int,
                           const int*, const double*, int, int, const int*, const double&, double*, int, int,
                           const int*);
template void gemm<std::complex<double>>(const DdlaContext*, char, char, int, int, int, const std::complex<double>&,
                                         const std::complex<double>*, int, int, const int*,
                                         const std::complex<double>*, int, int, const int*,
                                         const std::complex<double>&, std::complex<double>*, int, int, const int*);
template void tran<double>(const DdlaContext*, char, int, int, const double&, const double*, const int*, const double&,
                           double*, const int*);
template void tran<std::complex<double>>(const DdlaContext*, char, int, int, const std::complex<double>&,
                                         const std::complex<double>*, const int*, const std::complex<double>&,
                                         std::complex<double>*, const int*);
template int gesv<double>(const DdlaContext*, int, int, double*, const int*, double*, const int*);
template int gesv<std::complex<double>>(const DdlaContext*, int, int, std::complex<double>*, const int*,
                                        std::complex<double>*, const int*);
template int posv<double>(const DdlaContext*, char, int, int, double*, const int*, double*, const int*);
template int posv<std::complex<double>>(const DdlaContext*, char, int, int, std::complex<double>*, const int*,
                                        std::complex<double>*, const int*);
template void geadd<double>(const DdlaContext*, char, int, int, const double&, const double*, const int*,
                            const double&, double*, const int*);
template void geadd<std::complex<double>>(const DdlaContext*, char, int, int, const std::complex<double>&,
                                          const std::complex<double>*, const int*, const std::complex<double>&,
                                          std::complex<double>*, const int*);

template class ResidentMatrix<double>;
template class ResidentMatrix<std::complex<double>>;
template class ResidentLU<double>;
template class ResidentLU<std::complex<double>>;
template void gemm<double>(char, char, int, int, int, const double&, const ResidentMatrix<double>&, const ResidentMatrix<double>&, const double&, ResidentMatrix<double>&);
template void gemm<double>(char, char, int, int, int, const double&, const ResidentMatrix<double>&, int, int, const ResidentMatrix<double>&, int, int, const double&, ResidentMatrix<double>&, int, int);
template void geadd<double>(char, int, int, const double&, const ResidentMatrix<double>&, const double&, ResidentMatrix<double>&);
template int gesv<double>(int, int, ResidentMatrix<double>&, ResidentMatrix<double>&);
template int posv<double>(char, int, int, ResidentMatrix<double>&, ResidentMatrix<double>&);
template void gemm<std::complex<double>>(char, char, int, int, int, const std::complex<double>&, const ResidentMatrix<std::complex<double>>&, const ResidentMatrix<std::complex<double>>&, const std::complex<double>&, ResidentMatrix<std::complex<double>>&);
template void gemm<std::complex<double>>(char, char, int, int, int, const std::complex<double>&, const ResidentMatrix<std::complex<double>>&, int, int, const ResidentMatrix<std::complex<double>>&, int, int, const std::complex<double>&, ResidentMatrix<std::complex<double>>&, int, int);
template void geadd<std::complex<double>>(char, int, int, const std::complex<double>&, const ResidentMatrix<std::complex<double>>&, const std::complex<double>&, ResidentMatrix<std::complex<double>>&);
template int gesv<std::complex<double>>(int, int, ResidentMatrix<std::complex<double>>&, ResidentMatrix<std::complex<double>>&);
template int posv<std::complex<double>>(char, int, int, ResidentMatrix<std::complex<double>>&,
                                         ResidentMatrix<std::complex<double>>&);
#endif // __MPI
} // namespace ddla_linalg
} // namespace ModuleBase
