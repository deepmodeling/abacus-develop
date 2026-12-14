#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include <algorithm>
#include <complex>

namespace hamilt
{
template <typename T, typename Device>
void exx_accum_op<T, Device>::operator()(
    const int count,
    const int nrxx,
    const std::size_t spin_stride,
    const T *potential,
    const T *source,
    const typename T::value_type weight,
    T *result) const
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
                const T value = potential[idx] * weight;
                result[idx] += source[ir] * value;
                if (spin_stride != 0)
                {
                    result[idx + spin_stride] += source[ir + nrxx] * value;
                }
            }
        }
    }
}

template class exx_accum_op<std::complex<float>, base_device::DEVICE_CPU>;
template class exx_accum_op<std::complex<double>, base_device::DEVICE_CPU>;
} // namespace hamilt
