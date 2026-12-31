#ifndef PW_RT_PT_OP_H
#define PW_RT_PT_OP_H

#include "source_base/module_device/types.h"

namespace hsolver
{
//! Column-dependent operations in the wavefunction precision on the target device.
template <typename T, typename Device>
class pt_op
{
  public:
    //! Replace Hx with Lx, or with rhs - Lx when a right-hand side is supplied.
    void shifted(
        int ld,
        int dim,
        int cols,
        const int *initial_col_idx,
        const double *shifts,
        T coeff,
        const T *x,
        const T *rhs,
        T *hx) const;

    //! Apply the shifted kinetic inverse and add the optional subspace correction.
    void kinetic(
        int ld,
        int dim,
        int cols,
        const int *initial_col_idx,
        const double *shifts,
        T coeff,
        const double *energy,
        const T *residual,
        const T *coarse,
        T *y) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename T>
class pt_op<T, base_device::DEVICE_GPU>
{
  public:
    //! Replace Hx with Lx, or with rhs - Lx when a right-hand side is supplied.
    void shifted(
        int ld,
        int dim,
        int cols,
        const int *initial_col_idx,
        const double *shifts,
        T coeff,
        const T *x,
        const T *rhs,
        T *hx) const;

    //! Apply the shifted kinetic inverse and add the optional subspace correction.
    void kinetic(
        int ld,
        int dim,
        int cols,
        const int *initial_col_idx,
        const double *shifts,
        T coeff,
        const double *energy,
        const T *residual,
        const T *coarse,
        T *y) const;
};
#endif
} // namespace hsolver
#endif
