#include "source_pw/module_pwdft/elecond_contract.h"

#include <complex>
#include <gtest/gtest.h>
#include <vector>

namespace elecond_test
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;

void check_contract(const int npol)
{
    const int nbands = 2;
    const int npw = 3;
    const int npwk_max = 4;
    const int nbasis = npol * npwk_max;

    std::vector<Complex> levc(static_cast<std::size_t>(nbands) * nbasis, Complex(0.0, 0.0));
    std::vector<Complex> v_psi(static_cast<std::size_t>(nbands) * nbasis, Complex(0.0, 0.0));
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int s = 0; s < npol; ++s)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const int idx = ib * nbasis + s * npwk_max + ig;
                levc[idx] = Complex(0.3 + 0.1 * ib + 0.4 * s, -0.2 + 0.15 * ig - 0.1 * s);
                v_psi[idx] = Complex(0.2 + 0.3 * s + 0.05 * ig, 0.1 * ib - 0.35 * s + 0.08 * ig);
            }
        }
    }

    // Put distinct sentinel values in the padding region [npw, npwk_max) to confirm they are ignored.
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int s = 0; s < npol; ++s)
        {
            const int pad = ib * nbasis + s * npwk_max + npw;
            levc[pad] = Complex(123.0, -456.0);
            v_psi[pad] = Complex(-789.0, 321.0);
        }
    }

    std::vector<Complex> pij(static_cast<std::size_t>(nbands) * nbands, Complex(-99.0, 99.0));
    elecond::contract_velocity_direction<double, Device>(nbands, npol, npw, npwk_max, levc.data(), v_psi.data(), pij.data());

    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int jb = 0; jb < nbands; ++jb)
        {
            Complex expected(0.0, 0.0);
            for (int s = 0; s < npol; ++s)
            {
                for (int ig = 0; ig < npw; ++ig)
                {
                    const int i_idx = ib * nbasis + s * npwk_max + ig;
                    const int j_idx = jb * nbasis + s * npwk_max + ig;
                    expected += std::conj(levc[i_idx]) * v_psi[j_idx];
                }
            }
            const Complex got = pij[ib + jb * nbands];
            EXPECT_NEAR(got.real(), expected.real(), 1.0e-12) << "npol=" << npol << " (" << ib << "," << jb << ")";
            EXPECT_NEAR(got.imag(), expected.imag(), 1.0e-12) << "npol=" << npol << " (" << ib << "," << jb << ")";
        }
    }
}
} // namespace elecond_test

TEST(EleCondContract, MatchesSpinorContraction)
{
    elecond_test::check_contract(1);
    elecond_test::check_contract(2);
}
