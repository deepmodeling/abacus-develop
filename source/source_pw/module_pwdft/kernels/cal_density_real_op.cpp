#include "source_pw/module_pwdft/kernels/cal_density_real_op.h"

#include <algorithm>
#include <complex>

namespace hamilt
{
template <typename T, typename Device>
void cal_density_real_op<T, Device>::operator()(
    const int count,
    const int nrxx,
    const std::size_t spin_stride,
    const T *target,
    const T *source,
    const std::size_t source_stride,
    const typename T::value_type inv_volume,
    T *density) const
{
    // Keep the inner loop contiguous while sharing even a single band across threads.
    constexpr int block = 1024;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
    for (int ib = 0; ib < count; ++ib)
    {
        for (int begin = 0; begin < nrxx; begin += block)
        {
            const int end = std::min(begin + block, nrxx);
            for (int ir = begin; ir < end; ++ir)
            {
                const std::size_t idx = static_cast<std::size_t>(ib) * nrxx + ir;
                T pair = target[idx] * std::conj(source[ir]);
                if (spin_stride != 0)
                {
                    pair += target[idx + spin_stride] * std::conj(source[ir + source_stride]);
                }
                density[idx] = pair * inv_volume;
            }
        }
    }
}

template class cal_density_real_op<std::complex<float>, base_device::DEVICE_CPU>;
template class cal_density_real_op<std::complex<double>, base_device::DEVICE_CPU>;
} // namespace hamilt
