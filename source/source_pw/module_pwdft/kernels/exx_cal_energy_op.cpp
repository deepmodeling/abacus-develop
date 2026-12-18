#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <cstddef>

namespace hamilt
{
template <typename Real, typename Device>
void exx_cal_energy_op<Real, Device>::operator()(
    const int nbands,
    const int npw,
    const int stride,
    const int *map,
    const std::complex<Real> *density,
    const Real *pot,
    const double weight,
    double *energy) const
{
    for (int ib = 0; ib < nbands; ++ib)
    {
        const std::complex<Real> *rho = density + static_cast<std::size_t>(ib) * stride;
        double sum = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : sum)
#endif
        for (int ig = 0; ig < npw; ++ig)
        {
            const int index = map == nullptr ? ig : map[ig];
            const double re = rho[index].real();
            const double im = rho[index].imag();
            sum += (re * re + im * im) * pot[ig];
        }
        energy[ib] += weight * sum;
    }
}

template <typename Real, typename Device>
void exx_cal_energy_op<Real, Device>::add_pair_norms(
    const int count,
    const int npw,
    const int stride,
    const int *map,
    const std::complex<Real> *rho,
    const double *weights,
    const double source_weight,
    double *spectrum) const
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ig = 0; ig < npw; ++ig)
    {
        const int index = map == nullptr ? ig : map[ig];
        double sum = 0.0;
        for (int ib = 0; ib < count; ++ib)
        {
            const std::size_t offset = static_cast<std::size_t>(ib) * stride + index;
            const double re = rho[offset].real();
            const double im = rho[offset].imag();
            sum += weights[ib] * (re * re + im * im);
        }
        spectrum[ig] += source_weight * sum;
    }
}

template <typename Real, typename Device>
void exx_cal_energy_op<Real, Device>::ace_norms(
    const int count,
    const int rank,
    const std::complex<Real> *c,
    double *norms) const
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < count; ++i)
    {
        const std::complex<Real> *column = c + static_cast<std::size_t>(i) * rank;
        double sum = 0.0;
        for (int j = 0; j < rank; ++j)
        {
            const double re = column[j].real();
            const double im = column[j].imag();
            sum += re * re + im * im;
        }
        norms[i] = sum;
    }
}

template class exx_cal_energy_op<float, base_device::DEVICE_CPU>;
template class exx_cal_energy_op<double, base_device::DEVICE_CPU>;
} // namespace hamilt
