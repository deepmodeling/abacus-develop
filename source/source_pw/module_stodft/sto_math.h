#ifndef STO_MATH_H
#define STO_MATH_H

#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_device/memory_op.h"

// Device dot with a host result, used by stochastic traces and their indicators.
// Both operands and both strides are significant.
template <typename Real, typename Device>
Real stochastic_dot(const int n, const Real* x, const int incx, const Real* y, const int incy)
{
    using ContainerDevice = typename container::PsiToContainer<Device>::type;
    Real* device_result = nullptr;
    base_device::memory::resize_memory_op<Real, Device>()(device_result, 1);
    container::kernels::blas_dot<Real, ContainerDevice>()(n, x, incx, y, incy, device_result);
    Real result = 0;
    base_device::memory::synchronize_memory_op<Real, base_device::DEVICE_CPU, Device>()(&result, device_result, 1);
    base_device::memory::delete_memory_op<Real, Device>()(device_result);
    return result;
}
#endif
