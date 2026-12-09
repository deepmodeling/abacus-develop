#include "../sto_spectral_bounds.h"
#include <functional>

#include "source_base/module_device/types.h"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <vector>

namespace
{

/// Diagonal operator with a prescribed spectrum: mimics H in the plane-wave
/// basis (a dense top from the kinetic cutoff, an isolated bottom state).
std::function<void(std::complex<double>*, std::complex<double>*, const int)> diagonal_operator(
        const std::vector<double>& eig)
{
    return [&eig](std::complex<double>* in, std::complex<double>* out, const int nbands) {
        for (int ib = 0; ib < nbands; ++ib)
        {
            for (size_t i = 0; i < eig.size(); ++i)
            {
                out[ib * eig.size() + i] = eig[i] * in[ib * eig.size() + i];
            }
        }
    };
}

std::vector<double> plane_wave_like_spectrum(const int n)
{
    // eigenvalues in [-0.42, 210] Ry, dense near the top: eps_i = Ecut*(i/n)^2 - 0.42
    std::vector<double> eig(n);
    for (int i = 0; i < n; ++i)
    {
        const double s = double(i + 1) / n;
        eig[i] = 210.0 * s * s - 0.42;
    }
    return eig;
}

} // namespace

TEST(StoDosQuality, lanczos_finds_the_extreme_eigenvalues)
{
    const int n = 2000;
    const std::vector<double> eig = plane_wave_like_spectrum(n);
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = diagonal_operator(eig);

    const ModuleIO::RangeBounds b
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 40, 1.0e-6, 1.0e-2, 0, 0u);

    // The hard requirement for a Chebyshev interval is containment: every
    // eigenvalue must be inside, otherwise |t| > 1 and T_n(t) diverges.  The
    // residual widening is sufficient for this particular test spectrum; it
    // is not a general containment theorem.
    EXPECT_LE(b.emin, eig.front()) << "lower bound must contain the spectrum";
    EXPECT_GE(b.emax, eig.back()) << "upper bound must contain the spectrum";
    // tightness: at most a couple of Ry wider than the true spectrum
    EXPECT_LE(b.emax - b.emin, (eig.back() - eig.front()) + 2.0);
    EXPECT_LE(b.steps, 40);
}

TEST(StoDosQuality, lanczos_bounds_contain_random_vector_rayleigh_quotients)
{
    // A random vector gives the *mean* of the spectrum, never the ends; the
    // Lanczos interval must contain it (and be much wider than it).
    const int n = 1000;
    const std::vector<double> eig = plane_wave_like_spectrum(n);
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = diagonal_operator(eig);
    const ModuleIO::RangeBounds b
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 30, 1.0e-8, 0.0, 0, 0u);

    double mean = 0.0;
    for (double e : eig)
    {
        mean += e;
    }
    mean /= n;
    EXPECT_LT(b.emin, mean);
    EXPECT_GT(b.emax, mean);
    // the width has to reflect the real spectrum, not the mean
    EXPECT_GT(b.emax - b.emin, 100.0);
}

TEST(StoDosQuality, lanczos_handles_a_degenerate_spectrum)
{
    // Every state has the same energy: after the first step the residual is
    // zero and the single Ritz value is exact.
    const int n = 300;
    std::vector<double> eig(n, 3.5);
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = diagonal_operator(eig);
    const ModuleIO::RangeBounds b
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 10, 1.0e-10, 0.0, 0, 0u);
    EXPECT_NEAR(b.emin, 3.5, 1.0e-8);
    EXPECT_NEAR(b.emax, 3.5, 1.0e-8);
    EXPECT_TRUE(b.converged);
}

TEST(StoDosQuality, lanczos_reports_narrow_spectrum_accurately)
{
    const int n = 500;
    std::vector<double> eig(n);
    for (int i = 0; i < n; ++i)
    {
        eig[i] = -1.0 + 2.0 * double(i) / (n - 1); // [-1, 1]
    }
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = diagonal_operator(eig);
    const ModuleIO::RangeBounds b
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 60, 1.0e-9, 1.0e-6, 0, 0u);
    EXPECT_LE(b.emin, -1.0);
    EXPECT_GE(b.emax, 1.0);
    EXPECT_LE(b.emax - b.emin, 2.0 + 0.05);
}

// Full reorthogonalisation vs the "spectrum adaptive" variant of T. Chen
// (arXiv:2308.15683): skipping the reorthogonalisation must still deliver the
// extreme Ritz values, so the interval is usable, while using fewer inner products.
TEST(StoDosQuality, reorthogonalisation_can_be_skipped_for_the_bounds)
{
    const int n = 3000;
    const std::vector<double> eig = plane_wave_like_spectrum(n);
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = diagonal_operator(eig);

    const ModuleIO::RangeBounds with
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 60, 1.0e-4, 1.0e-2, 0, 0u, false, true);
    const ModuleIO::RangeBounds without
        = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(apply_H, n, 60, 1.0e-4, 1.0e-2, 0, 0u, false, false);

    std::cout << "[reorth  ] interval [" << with.emin << ", " << with.emax << "] " << with.seconds << " s\n";
    std::cout << "[no reorth] interval [" << without.emin << ", " << without.emax << "] " << without.seconds << " s\n";

    // both must contain the spectrum and agree on the ends
    EXPECT_LE(with.emin, eig.front());
    EXPECT_GE(with.emax, eig.back());
    EXPECT_LE(without.emin, eig.front());
    EXPECT_GE(without.emax, eig.back());
    EXPECT_NEAR(without.emin, with.emin, 1.0);
    EXPECT_NEAR(without.emax, with.emax, 1.0);
}

TEST(StoSpectralGrowth, uses_the_same_affine_map_as_the_expansion)
{
    const std::complex<double> start(1.0, 0.0);
    const std::vector<double> high{1.5};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> hhigh = diagonal_operator(high);
    const double growth = ModuleIO::chebyshev_growth_check<base_device::DEVICE_CPU>(
        hhigh, 1, 10, -1.0, 1.0, &start, 1);
    EXPECT_NEAR(growth, 7563.5, 1e-9);
    const std::vector<double> edge{1.0};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> hedge = diagonal_operator(edge);
    const double bounded = ModuleIO::chebyshev_growth_check<base_device::DEVICE_CPU>(
        hedge, 1, 10, 1.0, 3.0, &start, 1);
    EXPECT_NEAR(bounded, 1.0, 1e-12);
}

TEST(StoSpectralGrowth, detects_a_state_missed_at_the_scf_order)
{
    const std::vector<double> spectrum{1.0001};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> h = diagonal_operator(spectrum);
    const std::complex<double> start(1.0, 0.0);
    const double low = ModuleIO::chebyshev_growth_check<base_device::DEVICE_CPU>(
        h, 1, 40, -1.0, 1.0, &start, 1);
    const double high = ModuleIO::chebyshev_growth_check<base_device::DEVICE_CPU>(
        h, 1, 600, -1.0, 1.0, &start, 1);
    EXPECT_LT(low, 1.5);
    EXPECT_GT(high, 1000.0);
}

TEST(StoDosQuality, exhausted_space_does_not_introduce_a_zero_eigenvalue)
{
    const std::vector<double> spectrum{3.5};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> h = diagonal_operator(spectrum);
    const ModuleIO::RangeBounds bounds = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(
        h, 1, 30, 1e-10, 0.0, 0, 0u, false, true, nullptr, 1);
    EXPECT_NEAR(bounds.ritz_min, 3.5, 1e-10);
    EXPECT_NEAR(bounds.ritz_max, 3.5, 1e-10);
}

TEST(StoSpectralGrowth, DenseProbeSeesDirectionsAbsentFromFirstTwoOrbitals)
{
    const std::vector<double> spectrum{0.5, 1.0, 4.0};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> h = diagonal_operator(spectrum);
    for (int column = 0; column < 2; ++column)
    {
        std::complex<double> orbital[3] = {};
        orbital[column] = 1.0;
        const double growth = ModuleIO::chebyshev_growth_check<base_device::DEVICE_CPU>(
            h, 3, 40, 0.0, 2.0, orbital, 3);
        EXPECT_LE(growth, 1.0);
    }
    const double dense = ModuleIO::random_chebyshev_growth_check<base_device::DEVICE_CPU>(
        h, 3, 3, 40, 0.0, 2.0, 0, 7u);
    EXPECT_GT(dense, 1e20);
    const double contained = ModuleIO::random_chebyshev_growth_check<base_device::DEVICE_CPU>(
        h, 3, 3, 40, 0.0, 4.1, 0, 7u);
    EXPECT_LE(contained, 1.0 + 1e-12);
}

TEST(StoSpectralBounds, PositiveSpectrumShiftAndExplicitStreamAreReproducible)
{
    const std::vector<double> spectrum{0.5, 1.0, 4.0};
    const std::vector<double> shifted{10.5, 11.0, 14.0};
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> h = diagonal_operator(spectrum);
    const std::function<void(std::complex<double>*, std::complex<double>*, int)> hs = diagonal_operator(shifted);
    const ModuleIO::RangeBounds a = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(h, 3, 30, 1e-10, 0.0, 0, 7u);
    const ModuleIO::RangeBounds b = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(hs, 3, 30, 1e-10, 0.0, 0, 9u);
    const ModuleIO::RangeBounds repeat = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(h, 3, 30, 1e-10, 0.0, 0, 7u);
    EXPECT_DOUBLE_EQ(a.emin, repeat.emin);
    EXPECT_DOUBLE_EQ(a.emax, repeat.emax);
    EXPECT_GT(a.emin, 0.0);
    EXPECT_NEAR(b.ritz_min - a.ritz_min, 10.0, 1e-10);
    EXPECT_NEAR(b.ritz_max - a.ritz_max, 10.0, 1e-10);
}
