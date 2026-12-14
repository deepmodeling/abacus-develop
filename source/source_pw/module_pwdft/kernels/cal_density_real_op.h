#ifndef CAL_DENSITY_REAL_OP_H
#define CAL_DENSITY_REAL_OP_H

#include "source_base/module_device/types.h"

#include <cstddef>

namespace hamilt
{
//! Contract the periodic target and conjugated source at each grid point.
//! spin_stride is the full target component offset in elements, zero for scalar orbitals.
template <typename T, typename Device>
class cal_density_real_op
{
  public:
    void operator()(
        const int count,
        const int nrxx,
        const std::size_t spin_stride,
        const T *target,
        const T *source,
        const std::size_t source_stride,
        const typename T::value_type inv_volume,
        T *density) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename T>
class cal_density_real_op<T, base_device::DEVICE_GPU>
{
  public:
    void operator()(
        const int count,
        const int nrxx,
        const std::size_t spin_stride,
        const T *target,
        const T *source,
        const std::size_t source_stride,
        const typename T::value_type inv_volume,
        T *density) const;
};
#endif
} // namespace hamilt

#endif // CAL_DENSITY_REAL_OP_H
