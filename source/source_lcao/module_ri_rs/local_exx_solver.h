#ifndef ABACUS_RIRS_LOCAL_EXX_SOLVER_H
#define ABACUS_RIRS_LOCAL_EXX_SOLVER_H

// Host-side assembly and forward and adjoint solves for the local RI-RS exchange fit.
#include "sparse_ao.h"

namespace rirs
{
namespace sparse
{
inline void scale_rows(Row& rhs, const Row& scale, int n, int p)
{
#pragma omp parallel for schedule(static) if (size_t(n)*p > 65536)
    for (int j = 0; j < p; ++j)
        for (int i = 0; i < n; ++i)
            rhs[i+size_t(n)*j] *= scale[i];
}

template<class Device>
Row solve_cached(Row gram, Row moment, const Row& scale, int p, double ridge, Row& factor)
{
    const int n = dimension(scale.size());
    if (!(ridge > 0.) || gram.size() != size_t(n) * n || moment.size() != size_t(n) * p)
        throw std::invalid_argument("Invalid local Gram dimensions or ridge");
    // D_s (X W X^T)^2 D_s + lambda I, with an elementwise square.
#pragma omp parallel for schedule(static) if (n > 256)
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            double& v = gram[i+size_t(n)*j];
            v = v*v*(scale[i]*scale[j]);
        }
    for (int i = 0; i < n; ++i) gram[size_t(i) * (n + 1)] += ridge;
    scale_rows(moment,scale,n,p);
    Device::factorize(gram,moment,n,p);
    factor.swap(gram);
    scale_rows(moment,scale,n,p);
    return moment;
}

template<class Device>
Row solve_reverse(const Row& factor, Row zbar, const Row& scale, int p)
{
    const int n = dimension(scale.size());
    scale_rows(zbar,scale,n,p);
    Device::solve(factor,zbar,n,p);
    scale_rows(zbar,scale,n,p);
    return zbar;
}

}
}
#endif
