#ifndef ABACUS_MATH_CHEBYSHEV_RECURRENCE_H
#define ABACUS_MATH_CHEBYSHEV_RECURRENCE_H

// Internal template definitions for checking the actual Chebyshev recurrence.
#include "math_chebyshev.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace ModuleBase
{
template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::apply_t0(const std::complex<REAL>* wavein, std::complex<REAL>* waveout,
                                      int size, const std::complex<REAL> coefficient)
{
    if (size == 0) { return; }
    // Match the established final-vector aliasing behavior: read the input
    // before clearing the output, even if their storage overlaps.
    std::complex<REAL>* saved = nullptr;
    resmem_complex_op()(saved, size);
    memcpy_complex_op()(saved, wavein, size);
    setmem_complex_op()(waveout, 0, size);
    container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(size, &coefficient, saved, 1, waveout, 1);
    delmem_complex_op()(saved);
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::recurs_complex(
    std::function<void(std::complex<REAL>* in, std::complex<REAL>* out, const int)> funA,
    std::complex<REAL>* arraynp1,
    std::complex<REAL>* arrayn,
    std::complex<REAL>* arrayn_1,
    const int N,
    const int LDA,
    const int m)
{
    funA(arrayn, arraynp1, m);
    const std::complex<REAL> two = 2.0;
    const std::complex<REAL> invone = -1.0;
    for (int ib = 0; ib < m; ++ib)
    {
        container::kernels::blas_scal<std::complex<REAL>, ct_Device>()(N, &two, arraynp1 + ib * LDA, 1);
        container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(N,
                                                                    &invone,
                                                                    arrayn_1 + ib * LDA,
                                                                    1,
                                                                    arraynp1 + ib * LDA,
                                                                    1);

        // for (int i = 0; i < N; ++i)
        // {
        //     arraynp1[i + ib * LDA] = REAL(2.0) * arraynp1[i + ib * LDA] - arrayn_1[i + ib * LDA];
        // }
    }
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::record_norms(const std::complex<REAL>* wave,
                                           int N, int LDA, int m, REAL* norms)
{
    if (N == 0)
    {
        base_device::memory::set_memory_op<REAL, Device>()(norms, 0, m);
        return;
    }
    for (int i = 0; i < m; ++i)
    {
        const REAL* column = reinterpret_cast<const REAL*>(wave + i * LDA);
        container::kernels::blas_dot<REAL, ct_Device>()(2 * N, column, 1, column, 1, norms + i);
    }
}

template <typename REAL, typename Device>
REAL Chebyshev<REAL, Device>::growth_padding(REAL norm0, REAL norm, int order, REAL radius, REAL stept) const
{
    const REAL roundoff = 32 * std::numeric_limits<REAL>::epsilon() * norder;
    if (norm0 == 0 || norm <= norm0 * (1 + roundoff)) { return 0; }
    const REAL growth = std::sqrt(norm / norm0);
    const REAL excess = std::isfinite(growth) ? std::cosh(std::acosh(growth) / order) - 1 : 1;
    return radius * excess + stept;
}

template <typename REAL, typename Device>
REAL Chebyshev<REAL, Device>::recurrence_padding(const REAL* norms, int m, REAL radius, REAL stept)
{
    std::vector<REAL> host_norms(norder * m);
    syncmem_var_d2h_op()(host_norms.data(), norms, host_norms.size());
#ifdef __MPI
    Parallel_Reduce::reduce_pool(host_norms.data(), host_norms.size());
#endif
    REAL padding = 0;
    for (int order = 1; order < norder; ++order)
    {
        for (int i = 0; i < m; ++i)
        {
            padding = std::max(padding, growth_padding(host_norms[i], host_norms[order * m + i], order, radius, stept));
        }
    }
    return padding;
}

template <typename REAL, typename Device>
REAL Chebyshev<REAL, Device>::polyvec_padding(const std::complex<REAL>* polywaveout,
                                               int N, int LDA, int m, REAL radius, REAL stept)
{
    if (m == 0) { return 0; }
    REAL* norms = nullptr;
    resmem_var_op()(norms, norder * m);
    for (int order = 0; order < norder; ++order)
    {
        record_norms(polywaveout + order * LDA * m, N, LDA, m, norms + order * m);
    }
    const REAL padding = recurrence_padding(norms, m, radius, stept);
    delmem_var_op()(norms);
    return padding;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::tracepolyA(
    std::function<void(std::complex<REAL>*, std::complex<REAL>*, const int)> funA,
    std::complex<REAL>* wavein, const int N, const int LDA, const int m)
{
    tracepolyA_impl(funA, wavein, N, LDA, m, nullptr);
}

template <typename REAL, typename Device>
REAL Chebyshev<REAL, Device>::tracepolyA_checked(
    std::function<void(std::complex<REAL>*, std::complex<REAL>*, const int)> funA,
    std::complex<REAL>* wavein, int N, int LDA, int m, REAL radius, REAL stept)
{
    if (m == 0) { std::fill(polytrace, polytrace + norder, REAL(0)); return 0; }
    REAL* norms = nullptr;
    resmem_var_op()(norms, norder * m);
    tracepolyA_impl(funA, wavein, N, LDA, m, norms);
    const REAL padding = recurrence_padding(norms, m, radius, stept);
    delmem_var_op()(norms);
    return padding;
}

} // namespace ModuleBase

#endif
