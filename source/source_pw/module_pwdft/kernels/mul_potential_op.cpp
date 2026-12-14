#include "source_pw/module_pwdft/kernels/mul_potential_op.h"

#include <algorithm>
#include <complex>
#include <cstddef>

namespace hamilt
{
template <typename T, typename Device>
void mul_potential_op<T, Device>::operator()(
    const int count,
    const int size,
    const typename T::value_type *pot,
    T *rho) const
{
    // Keep the inner loop contiguous while sharing even a single band across threads.
    constexpr int block = 1024;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
    for (int ib = 0; ib < count; ++ib)
    {
        for (int begin = 0; begin < size; begin += block)
        {
            const int end = std::min(begin + block, size);
            for (int ig = begin; ig < end; ++ig)
            {
                rho[static_cast<std::size_t>(ib) * size + ig] *= pot[ig];
            }
        }
    }
}

template class mul_potential_op<std::complex<float>, base_device::DEVICE_CPU>;
template class mul_potential_op<std::complex<double>, base_device::DEVICE_CPU>;
} // namespace hamilt
