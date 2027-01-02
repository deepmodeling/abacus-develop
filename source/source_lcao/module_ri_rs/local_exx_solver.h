#ifndef ABACUS_RIRS_LOCAL_EXX_SOLVER_H
#define ABACUS_RIRS_LOCAL_EXX_SOLVER_H

// Host-side assembly and forward and adjoint solves for the local RI-RS exchange fit.
#include "sparse_ao.h"

namespace rirs
{
namespace sparse
{
inline void scale_rows(RealArray& rhs, const RealArray& scale, int n, int nrhs)
{
    constexpr size_t min_omp_elems = 65536;
    const size_t rhs_elems = size_t(n) * nrhs;
#pragma omp parallel for schedule(static) if (rhs_elems > min_omp_elems)
    for (int j = 0; j < nrhs; ++j)
        for (int i = 0; i < n; ++i)
            rhs[i+size_t(n)*j] *= scale[i];
}

template<class Device>
RealArray fit_gram(RealArray gram, RealArray fit_rhs, const RealArray& scale, int nrhs, double ridge, RealArray& factor)
{
    const int n = dimension(scale.size());
    if (!(ridge > 0.)) throw std::invalid_argument("Invalid local Gram ridge");
    const bool gram_shape = gram.size() == size_t(n) * n;
    const bool rhs_shape = fit_rhs.size() == size_t(n) * nrhs;
    if (!gram_shape || !rhs_shape) throw std::invalid_argument("Invalid local Gram dimensions");
    // D_s (X W X^T)^2 D_s + lambda I, with an elementwise square.
    constexpr int min_omp_rows = 256;
#pragma omp parallel for schedule(static) if (n > min_omp_rows)
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            double& overlap = gram[i+size_t(n)*j];
            overlap = overlap*overlap*(scale[i]*scale[j]);
        }
    for (int i = 0; i < n; ++i) gram[size_t(i) * (n + 1)] += ridge;
    scale_rows(fit_rhs,scale,n,nrhs);
    Device::factor_gram(gram,fit_rhs,n,nrhs);
    factor.swap(gram);
    scale_rows(fit_rhs,scale,n,nrhs);
    return fit_rhs;
}

template<class Device>
RealArray gram_adjoint(const RealArray& factor, RealArray zbar, const RealArray& scale, int nrhs)
{
    const int n = dimension(scale.size());
    scale_rows(zbar,scale,n,nrhs);
    Device::solve_gram(factor,zbar,n,nrhs);
    scale_rows(zbar,scale,n,nrhs);
    return zbar;
}

}
}
#endif
