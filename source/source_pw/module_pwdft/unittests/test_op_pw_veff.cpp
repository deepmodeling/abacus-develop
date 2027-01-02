#include "source_pw/module_pwdft/op_pw_veff.h"

#include "source_basis/module_pw/pw_basis_k.h"

#include <cmath>
#include <complex>
#include <cstddef>
#include <gtest/gtest.h>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
using Device = base_device::DEVICE_CPU;

#ifdef _OPENMP
class OpenMPSettingsGuard
{
  public:
    OpenMPSettingsGuard()
    {
        previous_threads_ = omp_get_max_threads();
        previous_levels_ = omp_get_max_active_levels();
        omp_set_num_threads(4);
        omp_set_max_active_levels(2);
        fftw_init_threads();
        // Match main.cpp: X/Z plans are threaded before entering the band region.
        fftw_plan_with_nthreads(4);
    }
    ~OpenMPSettingsGuard()
    {
        omp_set_num_threads(previous_threads_);
        omp_set_max_active_levels(previous_levels_);
        fftw_plan_with_nthreads(previous_threads_);
    }

  private:
    int previous_threads_ = 1;
    int previous_levels_ = 1;
};
#endif

template <typename Real>
void compare_veff(const int requested_bands, const bool xprime)
{
#ifdef _OPENMP
    const OpenMPSettingsGuard settings_guard;
#endif
    const std::string precision = std::is_same<Real, float>::value ? "single" : "double";
    ModulePW::PW_Basis_K basis("cpu", precision);
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> kpoints[2] = {
        ModuleBase::Vector3<double>(0.1, 0.2, 0.3), ModuleBase::Vector3<double>(0.4, -0.2, 0.1)};
    basis.initgrids(6.0, lattice, 8, 8, 8);
    basis.initparameters(false, 4.0, 2, kpoints, 1, xprime);
    basis.setuptransform();
    basis.collect_local_pw();

    const std::size_t potential_size = static_cast<std::size_t>(basis.nrxx) * 2;
    std::vector<Real> veff(potential_size);
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        veff[ir] = static_cast<Real>(0.7 + 0.3 * std::sin(0.11 * ir) + 0.2 * std::cos(0.07 * ir));
        veff[basis.nrxx + ir] = static_cast<Real>(-0.4 + 0.2 * std::cos(0.09 * ir));
    }
    const std::vector<int> isk = {0, 1};
    using OpPw = hamilt::OperatorPW<std::complex<Real>, Device>;
    hamilt::Veff<OpPw> op(isk.data(), veff.data(), 2, basis.nrxx, &basis);
    const int nbasis = basis.npwk_max;
    const double tolerance = std::is_same<Real, float>::value ? 2.0e-5 : 1.0e-12;

    // Reuse one operator across fallback, parallel calls, k-points and spin offsets.
    const int band_counts[3] = {4, requested_bands, requested_bands};
    for (int nbands : band_counts)
    {
        const std::size_t wavefunction_size = static_cast<std::size_t>(nbands) * nbasis;
        std::vector<std::complex<Real>> psi_in(wavefunction_size);
        for (int ib = 0; ib < nbands; ++ib)
        {
            for (int ig = 0; ig < nbasis; ++ig)
            {
                const Real re = static_cast<Real>(std::sin(0.13 * (ib + 1) * (ig + 1)));
                const Real im = static_cast<Real>(std::cos(0.17 * (ib + 2) * (ig + 1)));
                psi_in[static_cast<std::size_t>(ib) * nbasis + ig] = std::complex<Real>(re, im);
            }
        }
        for (int ik = 0; ik < 2; ++ik)
        {
            op.init(ik);
            std::vector<std::complex<Real>> initial(wavefunction_size);
            for (std::size_t idx = 0; idx < initial.size(); ++idx)
            {
                const Real re = static_cast<Real>(0.01 * static_cast<double>(idx % 7));
                const Real im = static_cast<Real>(-0.02 * static_cast<double>(idx % 5));
                initial[idx] = std::complex<Real>(re, im);
            }
            std::vector<std::complex<Real>> hpsi_serial = initial;
            std::vector<std::complex<Real>> hpsi_parallel = initial;
            const int ngk_ik = basis.npwk[ik];
#ifdef _OPENMP
            omp_set_num_threads(1);
#endif
            op.act(nbands, nbasis, 1, psi_in.data(), hpsi_serial.data(), ngk_ik, false);
#ifdef _OPENMP
            omp_set_num_threads(4);
#endif
            op.act(nbands, nbasis, 1, psi_in.data(), hpsi_parallel.data(), ngk_ik, false);
#ifdef _OPENMP
            EXPECT_EQ(omp_get_max_active_levels(), 2);
#endif
            for (int ib = 0; ib < nbands; ++ib)
            {
                for (int ig = 0; ig < ngk_ik; ++ig)
                {
                    const std::size_t idx = static_cast<std::size_t>(ib) * nbasis + ig;
                    EXPECT_NEAR(hpsi_parallel[idx].real(), hpsi_serial[idx].real(), tolerance)
                        << nbands << ":" << ik << ":" << ib << ":" << ig;
                    EXPECT_NEAR(hpsi_parallel[idx].imag(), hpsi_serial[idx].imag(), tolerance)
                        << nbands << ":" << ik << ":" << ib << ":" << ig;
                }
            }
        }
    }
}
} // namespace

class VeffPW : public testing::TestWithParam<std::tuple<int, bool>>
{
};

TEST_P(VeffPW, ThreadedOperatorMatchesSerialPath)
{
    const int nbands = std::get<0>(GetParam());
    const bool xprime = std::get<1>(GetParam());
    compare_veff<double>(nbands, xprime);
}

#ifdef __FLOAT_FFTW
TEST_P(VeffPW, FloatThreadedOperatorMatchesSerialPath)
{
    const int nbands = std::get<0>(GetParam());
    const bool xprime = std::get<1>(GetParam());
    compare_veff<float>(nbands, xprime);
}
#endif

INSTANTIATE_TEST_SUITE_P(BandCountsAndFFTOrder, VeffPW, testing::Combine(testing::Values(4, 16, 17), testing::Bool()));
