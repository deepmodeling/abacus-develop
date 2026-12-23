#ifndef MUL_POTENTIAL_OP_H
#define MUL_POTENTIAL_OP_H

#include "source_base/module_device/types.h"

namespace hamilt
{
//! Multiply each pair density by the same real kernel on the local reciprocal grid.
template <typename T, typename Device>
class mul_potential_op
{
  public:
    void operator()(
        const int count,
        const int size,
        const typename T::value_type *pot,
        T *rho) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename T>
class mul_potential_op<T, base_device::DEVICE_GPU>
{
  public:
    void operator()(
        const int count,
        const int size,
        const typename T::value_type *pot,
        T *rho) const;
};
#endif

} // namespace hamilt

#endif // MUL_POTENTIAL_OP_H
