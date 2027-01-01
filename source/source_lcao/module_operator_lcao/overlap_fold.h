#ifndef ABACUS_LCAO_OVERLAP_FOLD_H
#define ABACUS_LCAO_OVERLAP_FOLD_H

#include "source_base/vector3.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <complex>
#include <map>
#include <memory>

namespace ModuleBase
{
class Matrix3;
}

namespace hamilt
{

void folding_overlap(
    const HContainer<double> &sR,
    const int npol,
    double *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type);

void folding_overlap(
    const HContainer<double> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type);

void folding_overlap(
    const HContainer<std::complex<double>> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type);

void folding_overlap_hybrid(
    const HContainer<double> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> &phase_hybrid,
    const int sk_ld,
    const int sk_type);

void folding_partial_overlap(
    const HContainer<double> &sR,
    const ModuleBase::Matrix3 &latvec,
    const double lat0,
    const int npol,
    std::complex<double> *partial_sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int ix,
    const int sk_ld,
    const int sk_type);

void folding_partial_overlap_hybrid(
    const HContainer<double> &sR,
    const ModuleBase::Matrix3 &latvec,
    const double lat0,
    const int npol,
    std::complex<double> *partial_sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> &phase_hybrid,
    const int ix,
    const int sk_ld,
    const int sk_type);

template <typename TR>
std::unique_ptr<HContainer<TR>> make_output_overlap(
    const HContainer<double> &sR, const Parallel_Orbitals *spinor_paraV);

} // namespace hamilt

#endif
