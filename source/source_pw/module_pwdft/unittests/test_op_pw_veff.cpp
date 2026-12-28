#include "source_pw/module_pwdft/op_pw_veff.h"

#include "source_basis/module_pw/pw_basis_k.h"

#include <cmath>
#include <complex>
#include <cstddef>
#include <gtest/gtest.h>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;
using OpPw = hamilt::OperatorPW<Complex, Device>;

void apply_veff(
    const ModulePW::PW_Basis_K &basis,
    const std::vector<double> &veff,
    const std::vector<int> &isk,
    const int ik,
    const int nbands,
    const Complex *psi_in,
    Complex *hpsi)
{
    hamilt::Veff<OpPw> op(isk.data(), veff.data(), 1, basis.nrxx, &basis);
    op.init(ik);
    const int nbasis = basis.npwk_max;
    const int ngk_ik = basis.npwk[ik];
    op.act(nbands, nbasis, 1, psi_in, hpsi, ngk_ik, false);
}
} // namespace

class VeffPW : public testing::TestWithParam<std::tuple<int, bool>>
{
};

TEST_P(VeffPW, ThreadedOperatorMatchesSerialPath)
{
    ModulePW::PW_Basis_K basis("cpu", "double");
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> kpoints[2] = {
        ModuleBase::Vector3<double>(0.1, 0.2, 0.3), ModuleBase::Vector3<double>(0.4, -0.2, 0.1)};
    basis.initgrids(6.0, lattice, 8, 8, 8);
    const bool xprime = std::get<1>(GetParam());
    basis.initparameters(false, 4.0, 2, kpoints, 1, xprime);
    basis.setuptransform();
    basis.collect_local_pw();

    std::vector<double> veff(static_cast<std::size_t>(basis.nrxx));
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        veff[ir] = 0.7 + 0.3 * std::sin(0.11 * ir) + 0.2 * std::cos(0.07 * ir);
    }
    std::vector<int> isk(2, 0);

    const int nbands = std::get<0>(GetParam());
    const int nbasis = basis.npwk_max;
    std::vector<Complex> psi_in(static_cast<std::size_t>(nbands) * nbasis);
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int ig = 0; ig < nbasis; ++ig)
        {
            const double re = std::sin(0.13 * (ib + 1) * (ig + 1));
            const double im = std::cos(0.17 * (ib + 2) * (ig + 1));
            psi_in[static_cast<std::size_t>(ib) * nbasis + ig] = Complex(re, im);
        }
    }

    for (int ik = 0; ik < 2; ++ik)
    {
        std::vector<Complex> initial(static_cast<std::size_t>(nbands) * nbasis);
        for (std::size_t idx = 0; idx < initial.size(); ++idx)
        {
            initial[idx] = Complex(0.01 * static_cast<double>(idx % 7), -0.02 * static_cast<double>(idx % 5));
        }
        std::vector<Complex> hpsi_serial = initial;
        std::vector<Complex> hpsi_parallel = initial;

#ifdef _OPENMP
        const int prev_threads = omp_get_max_threads();
        omp_set_num_threads(1);
#endif
        apply_veff(basis, veff, isk, ik, nbands, psi_in.data(), hpsi_serial.data());
#ifdef _OPENMP
        omp_set_num_threads(4);
#endif
        apply_veff(basis, veff, isk, ik, nbands, psi_in.data(), hpsi_parallel.data());
#ifdef _OPENMP
        omp_set_num_threads(prev_threads);
#endif

        for (int ib = 0; ib < nbands; ++ib)
        {
            for (int ig = 0; ig < basis.npwk[ik]; ++ig)
            {
                const std::size_t idx = static_cast<std::size_t>(ib) * nbasis + ig;
                EXPECT_NEAR(hpsi_parallel[idx].real(), hpsi_serial[idx].real(), 1.0e-12)
                    << ik << ":" << ib << ":" << ig;
                EXPECT_NEAR(hpsi_parallel[idx].imag(), hpsi_serial[idx].imag(), 1.0e-12)
                    << ik << ":" << ib << ":" << ig;
            }
        }
    }
}

INSTANTIATE_TEST_SUITE_P(BandCountsAndFFTOrder, VeffPW, testing::Combine(testing::Values(4, 16, 17), testing::Bool()));
