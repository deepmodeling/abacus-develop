#include "mixing.h"

#include "source_base/module_container/base/third_party/blas.h"

#include <climits>

namespace Base_Mixing
{
namespace
{
// Both the row count and the column stride must fit the LP64 BLAS interface.
constexpr bool fits_gemv(size_t length)
{
    return length <= INT_MAX;
}

static_assert(fits_gemv(INT_MAX), "GEMV accepts INT_MAX rows");
static_assert(!fits_gemv(size_t{INT_MAX} + 1), "Wider strides require size_t indexing");

template <typename T>
void combine_history(const Mixing_Data& mdata, const T* history, const T* weights, T* data_mix)
{
    const size_t length = mdata.length;
    if (fits_gemv(length))
    {
        const int rows = static_cast<int>(length);
        container::BlasConnector::gemv('N', rows, mdata.ndim_use, 1.0, history, rows, weights, 1, 0.0, data_mix, 1);
        return;
    }

    detail::sum_history_rows(length, mdata.ndim_use, history, weights, data_mix);
}
} // namespace

template <typename T>
void detail::sum_history_rows(size_t length, int columns, const T* history, const T* weights, T* data_mix)
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < length; ++i)
    {
        T sum = T();
        for (int j = 0; j < columns; ++j)
        {
            sum += history[j * length + i] * weights[j];
        }
        data_mix[i] = sum;
    }
}

template void detail::sum_history_rows(size_t, int, const double*, const double*, double*);
template void detail::sum_history_rows(size_t,
                                       int,
                                       const std::complex<double>*,
                                       const std::complex<double>*,
                                       std::complex<double>*);

void Mixing::push_data(Mixing_Data& mdata,
                       const double* data_in,
                       const double* data_out,
                       std::function<void(double*)> screen,
                       const bool& need_calcoef)
{
    const size_t length = mdata.length;
    this->push_data(
        mdata,
        data_in,
        data_out,
        screen,
        [this, length](double* out, const double* in, const double* sres) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
            for (size_t i = 0; i < length; ++i)
            {
                out[i] = in[i] + this->mixing_beta * sres[i];
            }
        },
        need_calcoef);
    return;
}

void Mixing::push_data(Mixing_Data& mdata,
                       const std::complex<double>* data_in,
                       const std::complex<double>* data_out,
                       std::function<void(std::complex<double>*)> screen,
                       const bool& need_calcoef)
{
    const size_t length = mdata.length;
    this->push_data(
        mdata,
        data_in,
        data_out,
        screen,
        [this, length](std::complex<double>* out, const std::complex<double>* in, const std::complex<double>* sres) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 256)
#endif
            for (size_t i = 0; i < length; ++i)
            {
                out[i] = in[i] + this->mixing_beta * sres[i];
            }
        },
        need_calcoef);
    return;
}

void Mixing::mix_data(const Mixing_Data& mdata, double* data_mix)
{
    if (mdata.length <= 0)
        return;
    double* FP_data = static_cast<double*>(mdata.data);
    if (mdata.ndim_use == 1)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
        for (size_t i = 0; i < mdata.length; ++i)
            data_mix[i] = FP_data[i];
        return;
    }
    combine_history(mdata, FP_data, coef.data(), data_mix);
}

void Mixing::mix_data(const Mixing_Data& mdata, std::complex<double>* data_mix)
{
    if (mdata.length <= 0)
        return;
    std::complex<double>* FP_data = static_cast<std::complex<double>*>(mdata.data);
    if (mdata.ndim_use == 1)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 256)
#endif
        for (size_t i = 0; i < mdata.length; ++i)
            data_mix[i] = FP_data[i];
        return;
    }
    const std::vector<std::complex<double>> coef_complex(coef.begin(), coef.end());
    combine_history(mdata, FP_data, coef_complex.data(), data_mix);
}
} // namespace Base_Mixing
