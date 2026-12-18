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

template <typename T, typename Device>
void exx_accum_op<T, Device>::add_pairs(
    const int count,
    const int grid,
    const std::size_t spin_stride,
    const int start,
    const int source,
    const typename T::value_type *weights,
    const T *potential,
    const T *states,
    T *images) const
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ir = 0; ir < grid; ++ir)
    {
        const std::size_t src = static_cast<std::size_t>(source) * grid + ir;
        T reverse = 0;
        T reverse_down = 0;
        for (int ib = 0; ib < count; ++ib)
        {
            const int i = start + ib;
            const std::size_t dst = static_cast<std::size_t>(i) * grid + ir;
            const T v = potential[static_cast<std::size_t>(ib) * grid + ir];
            const T forward = weights[source] * v;
            images[dst] += states[src] * forward;
            if (spin_stride != 0)
            {
                images[dst + spin_stride] += states[src + spin_stride] * forward;
            }
            if (i != source && weights[i] != 0)
            {
                const T back = weights[i] * std::conj(v);
                reverse += states[dst] * back;
                if (spin_stride != 0)
                {
                    reverse_down += states[dst + spin_stride] * back;
                }
            }
        }
        images[src] += reverse;
        if (spin_stride != 0)
        {
            images[src + spin_stride] += reverse_down;
        }
    }
}

template class exx_accum_op<std::complex<float>, base_device::DEVICE_CPU>;
template class exx_accum_op<std::complex<double>, base_device::DEVICE_CPU>;
} // namespace hamilt
