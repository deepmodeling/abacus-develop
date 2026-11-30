// LaConnector kind native: ScaLAPACK on host memory.

#include "source_base/module_external/la/la_kinds.h"

#ifdef __MPI
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace ModuleBase
{

namespace
{
using Complex = std::complex<double>;

// ---- ScaLAPACK by scalar type ------------------------------------------------

void sl_gemm(char ta, char tb, int m, int n, int k, const double& alpha, const double* A, int ia, int ja,
             const int* da, const double* B, int ib, int jb, const int* db, const double& beta, double* C, int ic,
             int jc, const int* dc)
{
    pdgemm_(&ta, &tb, &m, &n, &k, &alpha, A, &ia, &ja, da, B, &ib, &jb, db, &beta, C, &ic, &jc, dc);
}
void sl_gemm(char ta, char tb, int m, int n, int k, const Complex& alpha, const Complex* A, int ia, int ja,
             const int* da, const Complex* B, int ib, int jb, const int* db, const Complex& beta, Complex* C, int ic,
             int jc, const int* dc)
{
    pzgemm_(&ta, &tb, &m, &n, &k, &alpha, A, &ia, &ja, da, B, &ib, &jb, db, &beta, C, &ic, &jc, dc);
}

void sl_geadd(char trans, int m, int n, const double& alpha, const double* A, int ia, int ja, const int* da,
              const double& beta, double* C, int ic, int jc, const int* dc)
{
    pdgeadd_(&trans, &m, &n, &alpha, A, &ia, &ja, da, &beta, C, &ic, &jc, dc);
}
void sl_geadd(char trans, int m, int n, const Complex& alpha, const Complex* A, int ia, int ja, const int* da,
              const Complex& beta, Complex* C, int ic, int jc, const int* dc)
{
    pzgeadd_(&trans, &m, &n, &alpha, A, &ia, &ja, da, &beta, C, &ic, &jc, dc);
}

void sl_trsm(char side, char uplo, char trans, char diag, int m, int n, const double* A, const int* da, double* B,
             const int* db)
{
    const double one = 1.0;
    const int i1 = 1;
    pdtrsm_(&side, &uplo, &trans, &diag, &m, &n, &one, A, &i1, &i1, da, B, &i1, &i1, db);
}
void sl_trsm(char side, char uplo, char trans, char diag, int m, int n, const Complex* A, const int* da, Complex* B,
             const int* db)
{
    const Complex one(1.0, 0.0);
    const int i1 = 1;
    pztrsm_(&side, &uplo, &trans, &diag, &m, &n, &one, A, &i1, &i1, da, B, &i1, &i1, db);
}

int sl_getrf(int m, int n, double* A, const int* da, int* ipiv)
{
    const int i1 = 1;
    int info = 0;
    pdgetrf_(&m, &n, A, &i1, &i1, da, ipiv, &info);
    return info;
}
int sl_getrf(int m, int n, Complex* A, const int* da, int* ipiv)
{
    const int i1 = 1;
    int info = 0;
    pzgetrf_(&m, &n, A, &i1, &i1, da, ipiv, &info);
    return info;
}

int sl_getrs(char trans, int n, int nrhs, const double* A, const int* da, const int* ipiv, double* B, const int* db)
{
    const int i1 = 1;
    int info = 0;
    pdgetrs_(&trans, &n, &nrhs, A, &i1, &i1, da, ipiv, B, &i1, &i1, db, &info);
    return info;
}
int sl_getrs(char trans, int n, int nrhs, const Complex* A, const int* da, const int* ipiv, Complex* B, const int* db)
{
    const int i1 = 1;
    int info = 0;
    pzgetrs_(&trans, &n, &nrhs, A, &i1, &i1, da, ipiv, B, &i1, &i1, db, &info);
    return info;
}

int sl_potrf(char uplo, int n, double* A, const int* da)
{
    int i1 = 1;
    int info = 0;
    pdpotrf_(&uplo, &n, A, &i1, &i1, const_cast<int*>(da), &info);
    return info;
}
int sl_potrf(char uplo, int n, Complex* A, const int* da)
{
    int i1 = 1;
    int info = 0;
    pzpotrf_(&uplo, &n, A, &i1, &i1, const_cast<int*>(da), &info);
    return info;
}

int sl_potrs(char uplo, int n, int nrhs, const double* A, const int* da, double* B, const int* db)
{
    const int i1 = 1;
    int info = 0;
    pdpotrs_(&uplo, &n, &nrhs, A, &i1, &i1, da, B, &i1, &i1, db, &info);
    return info;
}
int sl_potrs(char uplo, int n, int nrhs, const Complex* A, const int* da, Complex* B, const int* db)
{
    const int i1 = 1;
    int info = 0;
    pzpotrs_(&uplo, &n, &nrhs, A, &i1, &i1, da, B, &i1, &i1, db, &info);
    return info;
}

int sl_hegst(char uplo, int n, double* A, const int* da, const double* B, const int* db, double& scale)
{
    const int ibtype = 1;
    const int i1 = 1;
    int info = 0;
    pdsygst_(&ibtype, &uplo, &n, A, &i1, &i1, da, B, &i1, &i1, db, &scale, &info);
    return info;
}
int sl_hegst(char uplo, int n, Complex* A, const int* da, const Complex* B, const int* db, double& scale)
{
    const int ibtype = 1;
    const int i1 = 1;
    int info = 0;
    pzhegst_(&ibtype, &uplo, &n, A, &i1, &i1, da, B, &i1, &i1, db, &scale, &info);
    return info;
}

int sl_heevd(char uplo, int n, double* A, const int* da, double* w, double* Z, const int* dz)
{
    const char jobz = 'V';
    const int i1 = 1;
    int info = 0;
    int lwork = -1;
    int liwork = -1;
    double work_query = 0.0;
    int iwork_query = 0;
    pdsyevd_(&jobz, &uplo, &n, A, &i1, &i1, da, w, Z, &i1, &i1, dz, &work_query, &lwork, &iwork_query, &liwork, &info);
    if (info != 0)
    {
        return info;
    }
    lwork = static_cast<int>(work_query) + 1;
    liwork = std::max(iwork_query, 1);
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    pdsyevd_(&jobz, &uplo, &n, A, &i1, &i1, da, w, Z, &i1, &i1, dz, work.data(), &lwork, iwork.data(), &liwork, &info);
    return info;
}
int sl_heevd(char uplo, int n, Complex* A, const int* da, double* w, Complex* Z, const int* dz)
{
    const char jobz = 'V';
    const int i1 = 1;
    int info = 0;
    int lwork = -1;
    int lrwork = -1;
    int liwork = -1;
    Complex work_query(0.0, 0.0);
    double rwork_query = 0.0;
    int iwork_query = 0;
    pzheevd_(&jobz, &uplo, &n, A, &i1, &i1, da, w, Z, &i1, &i1, dz, &work_query, &lwork, &rwork_query, &lrwork,
             &iwork_query, &liwork, &info);
    if (info != 0)
    {
        return info;
    }
    lwork = static_cast<int>(work_query.real()) + 1;
    lrwork = static_cast<int>(rwork_query) + 1;
    liwork = std::max(iwork_query, 1);
    std::vector<Complex> work(lwork);
    std::vector<double> rwork(lrwork);
    std::vector<int> iwork(liwork);
    pzheevd_(&jobz, &uplo, &n, A, &i1, &i1, da, w, Z, &i1, &i1, dz, work.data(), &lwork, rwork.data(), &lrwork,
             iwork.data(), &liwork, &info);
    return info;
}

// ---- local block helpers -------------------------------------------------------

// Process coordinates and the global (0-based) index of local index i along
// one dimension of a block-cyclic descriptor.
struct Axis
{
    int nprocs = 1;
    int iproc = 0;
    int block = 1;
    int src = 0;

    int global(const int i) const
    {
        const int offset = (iproc - src + nprocs) % nprocs;
        return ((i / block) * nprocs + offset) * block + i % block;
    }
};

void axes(const LaDesc& d, Axis& rows, Axis& cols)
{
    int nprow = 0;
    int npcol = 0;
    int myrow = 0;
    int mycol = 0;
    Cblacs_gridinfo(d.ictxt(), &nprow, &npcol, &myrow, &mycol);
    rows.nprocs = nprow;
    rows.iproc = myrow;
    rows.block = d.mb();
    rows.src = d.desc[6];
    cols.nprocs = npcol;
    cols.iproc = mycol;
    cols.block = d.nb();
    cols.src = d.desc[7];
}

bool same_layout(const LaDesc& a, const LaDesc& b)
{
    return a.ictxt() == b.ictxt() && a.mb() == b.mb() && a.nb() == b.nb() && a.desc[6] == b.desc[6]
           && a.desc[7] == b.desc[7];
}
} // namespace

template <typename T>
void LaNative<T>::pgemm(char transa, char transb, int m, int n, int k, const T& alpha, const T* A, int ia, int ja,
                        const LaDesc& descA, const T* B, int ib, int jb, const LaDesc& descB, const T& beta, T* C,
                        int ic, int jc, const LaDesc& descC)
{
    sl_gemm(transa, transb, m, n, k, alpha, A, ia, ja, descA.desc, B, ib, jb, descB.desc, beta, C, ic, jc, descC.desc);
}

template <typename T>
void LaNative<T>::pgeadd(char trans, int m, int n, const T& alpha, const T* A, int ia, int ja, const LaDesc& descA,
                         const T& beta, T* C, int ic, int jc, const LaDesc& descC)
{
    sl_geadd(trans, m, n, alpha, A, ia, ja, descA.desc, beta, C, ic, jc, descC.desc);
}

template <typename T>
void LaNative<T>::pdam(int n, const T& alpha, T* A, const LaDesc& descA)
{
    Axis rows;
    Axis cols;
    axes(descA, rows, cols);
    const int nr = descA.local_rows();
    const int nc = descA.local_cols();
    for (int jl = 0; jl < nc; ++jl)
    {
        const int jg = cols.global(jl);
        if (jg >= n)
        {
            continue;
        }
        // The local row of global row jg, when this process owns it.
        const int block_row = jg / rows.block;
        if ((block_row + rows.src) % rows.nprocs != rows.iproc)
        {
            continue;
        }
        const int il = (block_row / rows.nprocs) * rows.block + jg % rows.block;
        if (il < nr)
        {
            A[static_cast<std::size_t>(jl) * descA.lld() + il] += alpha;
        }
    }
}

template <typename T>
void LaNative<T>::pdgmm(char side, int m, int n, const T* A, const LaDesc& descA, const Real* x, T* C,
                        const LaDesc& descC)
{
    if (!same_layout(descA, descC))
    {
        throw std::invalid_argument("LaConnector::pdgmm: A and C need the same blocks on the same grid");
    }
    Axis rows;
    Axis cols;
    axes(descA, rows, cols);
    const int nr = std::min(descA.local_rows(), descC.local_rows());
    const int nc = std::min(descA.local_cols(), descC.local_cols());
    const bool left = (side == 'L' || side == 'l');
    for (int jl = 0; jl < nc; ++jl)
    {
        const int jg = cols.global(jl);
        if (jg >= n)
        {
            continue;
        }
        for (int il = 0; il < nr; ++il)
        {
            const int ig = rows.global(il);
            if (ig >= m)
            {
                continue;
            }
            const Real scale = left ? x[ig] : x[jg];
            C[static_cast<std::size_t>(jl) * descC.lld() + il]
                = scale * A[static_cast<std::size_t>(jl) * descA.lld() + il];
        }
    }
}

template <typename T>
void LaNative<T>::ptrtrs(char side, char uplo, char trans, char diag, int m, int n, const T* A, const LaDesc& descA,
                         T* B, const LaDesc& descB)
{
    sl_trsm(side, uplo, trans, diag, m, n, A, descA.desc, B, descB.desc);
}

template <typename T>
int LaNative<T>::pgetrf(int m, int n, T* A, const LaDesc& descA, int* ipiv)
{
    return sl_getrf(m, n, A, descA.desc, ipiv);
}

template <typename T>
void LaNative<T>::pgetrs(char trans, int n, int nrhs, const T* A, const LaDesc& descA, const int* ipiv, T* B,
                         const LaDesc& descB)
{
    const int info = sl_getrs(trans, n, nrhs, A, descA.desc, ipiv, B, descB.desc);
    if (info != 0)
    {
        throw std::runtime_error("LaConnector::pgetrs: p?getrs info " + std::to_string(info));
    }
}

template <typename T>
int LaNative<T>::ppotrf(char uplo, int n, T* A, const LaDesc& descA)
{
    return sl_potrf(uplo, n, A, descA.desc);
}

template <typename T>
void LaNative<T>::ppotrs(char uplo, int n, int nrhs, const T* A, const LaDesc& descA, T* B, const LaDesc& descB)
{
    const int info = sl_potrs(uplo, n, nrhs, A, descA.desc, B, descB.desc);
    if (info != 0)
    {
        throw std::runtime_error("LaConnector::ppotrs: p?potrs info " + std::to_string(info));
    }
}

template <typename T>
void LaNative<T>::phegst(char uplo, int n, T* A, const LaDesc& descA, const T* factor, const LaDesc& descB)
{
    double scale = 1.0;
    const int info = sl_hegst(uplo, n, A, descA.desc, factor, descB.desc, scale);
    if (info != 0 || scale != 1.0)
    {
        throw std::runtime_error("LaConnector::phegst: p?hegst info " + std::to_string(info) + ", scale "
                                 + std::to_string(scale));
    }
}

template <typename T>
int LaNative<T>::pheevd(char uplo, int n, int nev, T* A, const LaDesc& descA, Real* w, T* Z, const LaDesc& descZ)
{
    // P?HEEVD writes all n eigenvectors into a Z distributed like A.
    const bool direct = same_layout(descA, descZ) && descZ.m() >= n && descZ.n() >= n;
    if (direct)
    {
        return sl_heevd(uplo, n, A, descA.desc, w, Z, descZ.desc);
    }
    std::vector<T> full(std::max<std::size_t>(descA.local_size(), 1));
    const int info = sl_heevd(uplo, n, A, descA.desc, w, full.data(), descA.desc);
    if (info == 0 && nev > 0)
    {
        sl_geadd('N', n, nev, T(1.0), full.data(), 1, 1, descA.desc, T(0.0), Z, 1, 1, descZ.desc);
    }
    return info;
}

template <typename T>
int LaNative<T>::phegvd(char uplo, int n, int nev, T* A, const LaDesc& descA, T* B, const LaDesc& descB, Real* w,
                        T* Z, const LaDesc& descZ)
{
    const int factor_info = ppotrf(uplo, n, B, descB);
    if (factor_info != 0)
    {
        return n + factor_info;
    }
    phegst(uplo, n, A, descA, B, descB);
    const int info = pheevd(uplo, n, nev, A, descA, w, Z, descZ);
    if (info != 0 || nev == 0)
    {
        return info;
    }
    // x = U^-1 y for B = U^H U, x = L^-H y for B = L L^H.
    const bool upper = (uplo == 'U' || uplo == 'u');
    ptrtrs('L', uplo, upper ? 'N' : 'C', 'N', n, nev, B, descB, Z, descZ);
    return 0;
}

template struct LaNative<double>;
template struct LaNative<std::complex<double>>;

} // namespace ModuleBase

#endif // __MPI
