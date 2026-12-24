#include "mixing.h"
#include <climits>

#include "source_base/module_container/base/third_party/blas.h"
namespace Base_Mixing
{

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

namespace
{
// An LP64 GEMV cannot express a history column stride larger than INT_MAX.
template<class T>
void combine_history(const Mixing_Data& data, const T* history, const T* weights, T* result)
{
    if (data.length <= INT_MAX)
    {
        const int rows = static_cast<int>(data.length);
        container::BlasConnector::gemv('N', rows, data.ndim_use, 1.0, history, rows, weights, 1, 0.0, result, 1);
        return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < data.length; ++i)
    {
        T value = T();
        for (int j = 0; j < data.ndim_use; ++j)
            value += history[i + data.length * j] * weights[j];
        result[i] = value;
    }
}
} // namespace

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
    // conver coef to complex
    std::vector<std::complex<double>> coef_complex(coef.size());
    for (int i = 0; i < coef.size(); ++i)
        coef_complex[i] = coef[i];
    combine_history(mdata, FP_data, coef_complex.data(), data_mix);
}
} // namespace Base_Mixing
