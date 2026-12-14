#ifndef VEC_MUL_CX_OP_H
#define VEC_MUL_CX_OP_H

#include "source_base/module_device/types.h"

#include <cstddef>

namespace hamilt
{
//! Accumulate the weighted pair potential times each source component.
//! spin_stride is the full target component offset in elements, zero for scalar orbitals.
template <typename T, typename Device>
class exx_accum_op
{
  public:
    void operator()(
        const int count,
        const int nrxx,
        const std::size_t spin_stride,
        const T *potential,
        const T *source,
        const typename T::value_type weight,
        T *result) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename T>
class exx_accum_op<T, base_device::DEVICE_GPU>
{
  public:
    void operator()(
        const int count,
        const int nrxx,
        const std::size_t spin_stride,
        const T *potential,
        const T *source,
        const typename T::value_type weight,
        T *result) const;
};
#endif
} // namespace hamilt

#endif // VEC_MUL_CX_OP_H
