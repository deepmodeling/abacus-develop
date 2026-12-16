#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <cstddef>

namespace hamilt
{
template <typename Real, typename Device>
void exx_cal_energy_op<Real, Device>::operator()(
    const int nbands,
    const int npw,
    const std::complex<Real> *density,
    const Real *pot,
    const double weight,
    double *energy) const
{
    for (int ib = 0; ib < nbands; ++ib)
    {
        const std::complex<Real> *rho = density + static_cast<std::size_t>(ib) * npw;
        double sum = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : sum)
#endif
        for (int ig = 0; ig < npw; ++ig)
        {
            const double re = rho[ig].real();
            const double im = rho[ig].imag();
            sum += (re * re + im * im) * pot[ig];
        }
        energy[ib] += weight * sum;
    }
}

template class exx_cal_energy_op<float, base_device::DEVICE_CPU>;
template class exx_cal_energy_op<double, base_device::DEVICE_CPU>;
} // namespace hamilt
