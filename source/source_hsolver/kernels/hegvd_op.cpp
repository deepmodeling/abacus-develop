#include "source_hsolver/kernels/hegvd_op.h"
#include "source_base/module_container/base/third_party/lapack.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <limits>
#include <vector>
#include <iostream>
#include <type_traits>

namespace lapackConnector = container::lapackConnector; // see "source_base/module_container/base/third_party/lapack.h"

namespace hsolver
{
// hegvd and sygvd; dn for dense?
template <typename T>
struct hegvd_op<T, base_device::DEVICE_CPU>
{
    using Real = typename GetTypeReal<T>::type;
    void operator()(const base_device::DEVICE_CPU* d,
                    const int nstart,
                    const int ldh,
                    const T* hcc,
                    T* scc,
                    Real* eigenvalue,
                    T* vcc)
    {
        for (int i = 0; i < nstart * ldh; i++)
        {
            vcc[i] = hcc[i];
        }
        int info = 0;
        // SYGVD needs more WORK than HEGVD when eigenvectors are requested.
        const bool real_problem = std::is_same<T, Real>::value;
        int lwork = real_problem ? 1 + 6 * nstart + 2 * nstart * nstart : 2 * nstart + nstart * nstart;
        T* work = new T[lwork];
        std::fill(work, work + lwork, T(0));

        int lrwork = 1 + 5 * nstart + 2 * nstart * nstart;
        Real* rwork = new Real[lrwork];
        std::fill(rwork, rwork + lrwork, Real(0));

        int liwork = 3 + 5 * nstart;
        int* iwork = new int[liwork];
        std::fill(iwork, iwork + liwork, 0);

        //===========================
        // calculate all eigenvalues
        //===========================
        lapackConnector::hegvd(1,
                                'V',
                                'U',
                                nstart,
                                vcc,
                                ldh,
                                scc,
                                ldh,
                                eigenvalue,
                                work,
                                lwork,
                                rwork,
                                lrwork,
                                iwork,
                                liwork,
                                info);

        if (info != 0)
        {
            std::cout << "Error: hegvd failed, linear dependent basis functions\n"
                      << ", wrong initialization of wavefunction, or wavefunction information loss\n"
                      << ", output overlap matrix scc.txt to check\n"
                      << std::endl;
            // print scc to file scc.txt
            std::ofstream ofs("scc.txt");
            for (int i = 0; i < nstart; i++)
            {
                for (int j = 0; j < nstart; j++)
                {
                    ofs << scc[i * ldh + j] << " ";
                }
                ofs << std::endl;
            }
            ofs.close();
        }
        assert(0 == info);

        delete[] work;
        delete[] rwork;
        delete[] iwork;
    }
};

// template <typename T>
// struct hegv_op<T, base_device::DEVICE_CPU>
// {
//     using Real = typename GetTypeReal<T>::type;
//     void operator()(const base_device::DEVICE_CPU* d,
//                     const int nbase,
//                     const int ldh,
//                     const T* hcc,
//                     T* scc,
//                     Real* eigenvalue,
//                     T* vcc)
//     {
//         for (int i = 0; i < nbase * ldh; i++)
//         {
//             vcc[i] = hcc[i];
//         }

//         int info = 0;

//         int lwork = 2 * nbase - 1;
//         T* work = new T[lwork];
//         Parallel_Reduce::ZEROS(work, lwork);

//         int lrwork = 3 * nbase - 2;
//         Real* rwork = new Real[lrwork];
//         Parallel_Reduce::ZEROS(rwork, lrwork);

//         //===========================
//         // calculate all eigenvalues
//         //===========================
//         LapackWrapper::xhegv(1, 'V', 'U', nbase, vcc, ldh, scc, ldh, eigenvalue, work, lwork, rwork, info);

//         if (info != 0)
//         {
//             std::cout << "Error: xhegv failed, linear dependent basis functions\n"
//                       << ", wrong initialization of wavefunction, or wavefunction information loss\n"
//                       << ", output overlap matrix scc.txt to check\n"
//                       << std::endl;
//             // print scc to file scc.txt
//             std::ofstream ofs("scc.txt");
//             for (int i = 0; i < nbase; i++)
//             {
//                 for (int j = 0; j < nbase; j++)
//                 {
//                     ofs << scc[i * ldh + j] << " ";
//                 }
//                 ofs << std::endl;
//             }
//             ofs.close();
//         }
//         assert(0 == info);

//         delete[] work;
//         delete[] rwork;
//     }
// };

// heevx and syevx
/**
 * @brief heevx computes the first m eigenvalues and their corresponding eigenvectors of
 * a complex generalized Hermitian-definite eigenproblem.
 *
 * both heevx and syevx are implemented through the `evx` interface of LAPACK.
 * wrapped in LapackWrapper::xheevx
 */
template <typename T>
struct heevx_op<T, base_device::DEVICE_CPU>
{
    using Real = typename GetTypeReal<T>::type;
    void operator()(const base_device::DEVICE_CPU* /*ctx*/,
                    const int nstart,
                    const int ldh,
                    const T* hcc,     // hcc
                    const int nbands, // nbands
                    Real* eigenvalue, // eigenvalue
                    T* vcc)           // vcc
    {
        T* aux = new T[nstart * ldh];
        for (int ii = 0; ii < nstart * ldh; ii++)
        {
            aux[ii] = hcc[ii];
        }

        int info = 0;
        int lwork = -1;
        T* work = new T[1];
        Real* rwork = new Real[7 * nstart];
        int* iwork = new int[5 * nstart];
        int* ifail = new int[nstart];

        // When lwork = -1, the demension of work will be assumed
        // Assume the denmension of work by output work[0]
        lapackConnector::heevx(
            'V',        // JOBZ = 'V':  Compute eigenvalues and eigenvectors.
            'I',        // RANGE = 'I': the IL-th through IU-th eigenvalues will be found.
            'L',        // UPLO = 'L':  Lower triangles of A and B are stored.
            nstart,     // N = base
            aux,        // A is COMPLEX*16 array  dimension (LDA, N)
            ldh,        // LDA = base
            0.0,        // Not referenced if RANGE = 'A' or 'I'.
            0.0,        // Not referenced if RANGE = 'A' or 'I'.
            1,          // IL: If RANGE='I', the index of the smallest eigenvalue to be returned. 1 <= IL <= IU <= N,
            nbands,     // IU: If RANGE='I', the index of the largest eigenvalue to be returned. 1 <= IL <= IU <= N,
            0.0,        // ABSTOL
            nbands,     // M: The total number of eigenvalues found.  0 <= M <= N. if RANGE = 'I', M = IU-IL+1.
            eigenvalue, // W store eigenvalues
            vcc,        // store eigenvector
            ldh,        // LDZ: The leading dimension of the array Z.
            work,
            lwork,
            rwork,
            iwork,
            ifail,
            info);

        lwork = int(get_real(work[0]));
        delete[] work;
        work = new T[lwork];

        // The A and B storage space is (nstart * ldh), and the data that really participates in the zhegvx
        // operation is (nstart * nstart). In this function, the data that A and B participate in the operation will
        // be extracted into the new local variables aux and bux (the internal of the function).
        // V is the output of the function, the storage space is also (nstart * ldh), and the data size of valid V
        // obtained by the zhegvx operation is (nstart * nstart) and stored in zux (internal to the function). When
        // the function is output, the data of zux will be mapped to the corresponding position of V.
        lapackConnector::heevx(
            'V',        // JOBZ = 'V':  Compute eigenvalues and eigenvectors.
            'I',        // RANGE = 'I': the IL-th through IU-th eigenvalues will be found.
            'L',        // UPLO = 'L':  Lower triangles of A and B are stored.
            nstart,     // N = base
            aux,        // A is COMPLEX*16 array  dimension (LDA, N)
            ldh,        // LDA = base
            0.0,        // Not referenced if RANGE = 'A' or 'I'.
            0.0,        // Not referenced if RANGE = 'A' or 'I'.
            1,          // IL: If RANGE='I', the index of the smallest eigenvalue to be returned. 1 <= IL <= IU <= N,
            nbands,     // IU: If RANGE='I', the index of the largest eigenvalue to be returned. 1 <= IL <= IU <= N,
            0.0,        // ABSTOL
            nbands,     // M: The total number of eigenvalues found.  0 <= M <= N. if RANGE = 'I', M = IU-IL+1.
            eigenvalue, // W store eigenvalues
            vcc,        // store eigenvector
            ldh,        // LDZ: The leading dimension of the array Z.
            work,
            lwork,
            rwork,
            iwork,
            ifail,
            info);

        delete[] aux;
        delete[] work;
        delete[] rwork;
        delete[] iwork;
        delete[] ifail;

        assert(0 == info);
    }
};

template <typename T>
HegvxStatus hegvx_op<T, base_device::DEVICE_CPU>::operator()(
    const base_device::DEVICE_CPU*, int n, int ld, T* h, T* s, int wanted, Real* w, T* z)
{
    HegvxStatus status = {0, 0, false};
    const size_t real_size = 7 * static_cast<size_t>(n);
    const size_t int_size = 5 * static_cast<size_t>(n);
    std::vector<Real> rwork(real_size);
    std::vector<int> iwork(int_size);
    std::vector<int> ifail(n);
    T query = 0;
    lapackConnector::hegvx(1, 'V', 'I', 'U', n, h, ld, s, ld, 0, 0, 1, wanted, 0,
                           status.found, w, z, ld, &query, -1, rwork.data(), iwork.data(), ifail.data(), status.info);
    if (status.info != 0)
    {
        return status;
    }
    const double requested = get_real(query);
    if (!std::isfinite(requested) || requested < 1 || requested > std::numeric_limits<int>::max())
    {
        return {-1001, 0, false};
    }
    const int lwork = static_cast<int>(requested);
    std::vector<T> work(lwork);
    status.found = 0;
    lapackConnector::hegvx(1, 'V', 'I', 'U', n, h, ld, s, ld, 0, 0, 1, wanted, 0,
                           status.found, w, z, ld, work.data(), lwork, rwork.data(), iwork.data(), ifail.data(), status.info);
    return status;
}

namespace
{
// In the original column order, build R^H R for just the independent
// columns. A rejected correction must not displace an earlier Ritz vector.
// Accumulate in double precision also for single-precision input.
template <typename T>
bool independent_columns(const T* s, int n, int ld, double tolerance, std::vector<int>& keep)
{
    using Complex = std::complex<double>;
    const size_t square = static_cast<size_t>(n) * n;
    std::vector<Complex> r(square);
    for (int j = 0; j < n; ++j)
    {
        const int rank = keep.size();
        Complex* const column = r.data() + rank * n;
        const double diagonal = get_real(s[j * ld + j]);
        double pivot = diagonal;
        for (int i = 0; i < rank; ++i)
        {
            const Complex* const previous = r.data() + i * n;
            Complex entry = s[j * ld + keep[i]];
            for (int k = 0; k < i; ++k)
            {
                entry -= std::conj(previous[k]) * column[k];
            }
            column[i] = entry / previous[i].real();
            pivot -= std::norm(column[i]);
        }
        const double cutoff = tolerance * diagonal;
        if (!std::isfinite(pivot) || pivot < -cutoff)
        {
            return false;
        }
        if (pivot > cutoff)
        {
            column[rank] = std::sqrt(pivot);
            keep.push_back(j);
        }
    }
    return true;
}

// On recovery, check the reduced Ritz equations and S orthonormality
// independently of LAPACK's return code. The full-space eigen-residual
// can still be nonzero until Davidson finishes expanding the subspace.
template <typename T, typename Real>
bool valid_ritz_pairs(const T* h, const T* s, int ld, const std::vector<int>& keep,
                      const T* vectors, const Real* w, int wanted)
{
    using Complex = std::complex<double>;
    const int rank = keep.size();
    const double tolerance = 8 * std::sqrt(std::numeric_limits<Real>::epsilon());
    std::vector<Complex> sx(rank);
    for (int band = 0; band < wanted; ++band)
    {
        const double energy = w[band];
        for (int i = 0; i < rank; ++i)
        {
            Complex hx = 0;
            sx[i] = 0;
            for (int j = 0; j < rank; ++j)
            {
                const int index = i <= j ? keep[j] * ld + keep[i] : keep[i] * ld + keep[j];
                const Complex hij = h[index];
                const Complex sij = s[index];
                const Complex coefficient = vectors[band * rank + j];
                hx += (i <= j ? hij : std::conj(hij)) * coefficient;
                sx[i] += (i <= j ? sij : std::conj(sij)) * coefficient;
            }
            const Complex rhs = energy * sx[i];
            const double scale = 1 + std::abs(hx) + std::abs(rhs);
            const double error = std::abs(hx - rhs);
            if (!std::isfinite(error) || error > tolerance * scale)
            {
                return false;
            }
        }
        for (int other = 0; other <= band; ++other)
        {
            Complex inner = 0;
            for (int i = 0; i < rank; ++i)
            {
                const Complex coefficient = vectors[other * rank + i];
                inner += std::conj(coefficient) * sx[i];
            }
            const double target = other == band ? 1 : 0;
            const double error = std::abs(inner - target);
            if (!std::isfinite(error) || error > tolerance)
            {
                return false;
            }
        }
    }
    return true;
}
} // namespace

template <typename T>
HegvxStatus hegvx_op<T, base_device::DEVICE_CPU>::solve_davidson(
    int n, int ld, const T* h, const T* s, int wanted, Real* w, T* z)
{
    const size_t square = static_cast<size_t>(n) * n;
    std::vector<T> a(square);
    std::vector<T> b(square);
    for (int j = 0; j < n; ++j)
    {
        const int count = j + 1;
        const int from = j * ld;
        const int to = j * n;
        std::copy_n(h + from, count, a.data() + to);
        std::copy_n(s + from, count, b.data() + to);
    }

    // LAPACK overwrites B with its upper Cholesky factor on success.
    // A tiny squared pivot relative to the original column norm can pass
    // POTRF despite losing independence to roundoff.
    const double roundoff = 64.0 * std::numeric_limits<Real>::epsilon();
    const double tolerance = std::max(1.e-10, roundoff);
    const size_t entries = static_cast<size_t>(n) * wanted;
    std::vector<T> vectors(entries);
    HegvxStatus status = (*this)(nullptr, n, n, a.data(), b.data(), wanted, w, vectors.data());
    bool dependent = status.info > n;
    if (!dependent && !status.complete(wanted))
    {
        return status;
    }
    for (int j = 0; j < n && !dependent; ++j)
    {
        const double pivot = get_real(b[j * n + j]);
        const double diagonal = get_real(s[j * ld + j]);
        dependent = !std::isfinite(pivot) || pivot * pivot <= tolerance * diagonal;
    }

    std::vector<int> keep;
    int rank = n;
    if (dependent)
    {
        const bool valid = independent_columns(s, n, ld, tolerance, keep);
        rank = keep.size();
        // A reduction to just the incoming bands cannot make progress.
        if (!valid || rank <= wanted || rank == n)
        {
            if (status.info == 0)
            {
                status.info = -1002;
            }
            return status;
        }
        for (int j = 0; j < rank; ++j)
        {
            for (int i = 0; i <= j; ++i)
            {
                const int original = keep[j] * ld + keep[i];
                a[j * rank + i] = h[original];
                b[j * rank + i] = s[original];
            }
        }
        status = (*this)(nullptr, rank, rank, a.data(), b.data(), wanted, w, vectors.data());
        if (!status.complete(wanted))
        {
            return status;
        }
        if (!valid_ritz_pairs(h, s, ld, keep, vectors.data(), w, wanted))
        {
            return {-1004, status.found, true};
        }
    }

    for (int j = 0; j < wanted; ++j)
    {
        T* const column = z + j * ld;
        if (dependent)
        {
            const T zero = 0;
            std::fill_n(column, n, zero);
        }
        if (!std::isfinite(w[j]))
        {
            return {-1003, status.found, dependent};
        }
        for (int i = 0; i < rank; ++i)
        {
            const T coefficient = vectors[j * rank + i];
            if (!std::isfinite(std::abs(coefficient)))
            {
                return {-1003, status.found, dependent};
            }
            const int row = dependent ? keep[i] : i;
            column[row] = coefficient;
        }
    }
    status.reduced = dependent;
    return status;
}

template struct hegvd_op<std::complex<float>, base_device::DEVICE_CPU>;
template struct hegvd_op<std::complex<double>, base_device::DEVICE_CPU>;

template struct heevx_op<std::complex<float>, base_device::DEVICE_CPU>;
template struct heevx_op<std::complex<double>, base_device::DEVICE_CPU>;

template struct hegvx_op<std::complex<float>, base_device::DEVICE_CPU>;
template struct hegvx_op<std::complex<double>, base_device::DEVICE_CPU>;

// template struct hegv_op<std::complex<float>, base_device::DEVICE_CPU>;
// template struct hegv_op<std::complex<double>, base_device::DEVICE_CPU>;
#ifdef __LCAO
template struct hegvd_op<double, base_device::DEVICE_CPU>;
template struct heevx_op<double, base_device::DEVICE_CPU>;
template struct hegvx_op<double, base_device::DEVICE_CPU>;
// template struct hegv_op<double, base_device::DEVICE_CPU>;
#endif
} // namespace hsolver
