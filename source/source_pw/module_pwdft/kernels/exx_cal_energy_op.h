#ifndef EXX_CAL_ENERGY_OP_H_
#define EXX_CAL_ENERGY_OP_H_

#include "source_base/module_device/types.h"

#include <complex>

namespace hamilt
{
//! A null map selects normalized compact densities. For FFT boxes weight includes 1/stride^2.
//! Accumulate the G-space exchange energy of one source into each target band.
template <typename Real, typename Device>
class exx_cal_energy_op
{
  public:
    void operator()(
        const int nbands,
        const int npw,
        const int stride,
        const int *map,
        const std::complex<Real> *density,
        const Real *pot,
        const double weight,
        double *energy) const;

    //! Accumulate the occupation-weighted pair density norms at each retained G.
    void add_pair_norms(
        const int count,
        const int npw,
        const int stride,
        const int *map,
        const std::complex<Real> *rho,
        const double *weights,
        const double source_weight,
        double *spectrum) const;

    //! Squared norm of each column of the ACE overlap matrix.
    void ace_norms(
        const int count,
        const int rank,
        const std::complex<Real> *c,
        double *norms) const;
};

#if defined(__CUDA) || defined(__ROCM)
template <typename Real>
class exx_cal_energy_op<Real, base_device::DEVICE_GPU>
{
  public:
    void operator()(
        const int nbands,
        const int npw,
        const int stride,
        const int *map,
        const std::complex<Real> *density,
        const Real *pot,
        const double weight,
        double *energy) const;

    //! Accumulate the occupation-weighted pair density norms at each retained G.
    void add_pair_norms(
        const int count,
        const int npw,
        const int stride,
        const int *map,
        const std::complex<Real> *rho,
        const double *weights,
        const double source_weight,
        double *spectrum) const;

    //! Squared norm of each column of the ACE overlap matrix.
    void ace_norms(
        const int count,
        const int rank,
        const std::complex<Real> *c,
        double *norms) const;
};
#endif
} // namespace hamilt

#endif // EXX_CAL_ENERGY_OP_H_
