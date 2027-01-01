#include "source_pw/module_rt/kernels/pt_op.h"

#include <complex>
#include <cstdint>

namespace hsolver
{
template <typename T, typename Device>
void pt_op<T, Device>::shifted(
    int ld,
    int dim,
    int cols,
    const int *initial_col_idx,
    const double *shifts,
    T coeff,
    const T *x,
    const T *rhs,
    T *hx) const
{
    using Real = typename T::value_type;
#pragma omp parallel for schedule(static) if (static_cast<int64_t>(dim) * cols > 8192)
    for (int j = 0; j < cols; ++j)
    {
        const int a = initial_col_idx ? initial_col_idx[j] : j;
        const Real shift = static_cast<Real>(shifts[a]);
        for (int i = 0; i < dim; ++i)
        {
            const int64_t k = static_cast<int64_t>(j) * ld + i;
            const T lhs = x[k] + coeff * (hx[k] - shift * x[k]);
            hx[k] = rhs ? rhs[k] - lhs : lhs;
        }
    }
}

template <typename T, typename Device>
void pt_op<T, Device>::kinetic(
    int ld,
    int dim,
    int cols,
    const int *initial_col_idx,
    const double *shifts,
    T coeff,
    const double *energy,
    const T *residual,
    const T *coarse,
    T *y) const
{
    using Real = typename T::value_type;
#pragma omp parallel for schedule(static) if (static_cast<int64_t>(dim) * cols > 8192)
    for (int j = 0; j < cols; ++j)
    {
        const int a = initial_col_idx ? initial_col_idx[j] : j;
        const Real shift = static_cast<Real>(shifts[a]);
        for (int i = 0; i < dim; ++i)
        {
            const int64_t k = static_cast<int64_t>(j) * ld + i;
            const T diagonal = T(1) + coeff * (static_cast<Real>(energy[i]) - shift);
            const T correction = coarse ? coarse[k] : T(0);
            y[k] = correction + residual[k] / diagonal;
        }
    }
}

template class pt_op<std::complex<float>, base_device::DEVICE_CPU>;
template class pt_op<std::complex<double>, base_device::DEVICE_CPU>;
} // namespace hsolver
