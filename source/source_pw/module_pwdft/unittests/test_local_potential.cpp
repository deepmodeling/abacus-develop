#include "source_pw/module_pwdft/local_potential.h"

#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <array>
#include <cmath>

TEST(LocalPotential, BareCoulombUsesPhysicalSquaredWavevectorAndZeroMean)
{
    const double g2[] = {0.0, 0.25, 4.0};
    const pw::ReciprocalShells shells{3, g2, 4.0, true};
    const double charge = 3.0;
    const double volume = 19.0;
    std::array<double, 3> result{};
    pw::vloc_coulomb(charge, shells, volume, result.data());
    const double prefactor = -ModuleBase::e2 * charge * ModuleBase::FOUR_PI / volume;
    EXPECT_DOUBLE_EQ(0.0, result[0]);
    EXPECT_NEAR(prefactor, result[1], 1e-13);
    EXPECT_NEAR(prefactor / 16.0, result[2], 1e-13);

    const pw::ReciprocalShells nonzero_shells{2, g2 + 1, 4.0, false};
    std::array<double, 2> nonzero{};
    pw::vloc_coulomb(charge, nonzero_shells, volume, nonzero.data());
    EXPECT_DOUBLE_EQ(result[1], nonzero[0]);
    EXPECT_DOUBLE_EQ(result[2], nonzero[1]);
}

TEST(LocalPotential, NumericalTransformOfGaussianAndScreenedCoulomb)
{
    // V(r) = exp(-r^2) - Z e^2 erf(r)/r has an analytic Fourier transform.
    // Eight bohr includes the Gaussian and the screened tail to machine precision.
    constexpr int mesh = 401;
    constexpr double dr = 0.02;
    constexpr double charge = 1.5;
    constexpr double volume = 37.0;
    const double pi = ModuleBase::PI;
    const double ze2 = charge * ModuleBase::e2;
    std::array<double, mesh> radii{};
    std::array<double, mesh> rab{};
    std::array<double, mesh> vloc{};
    rab.fill(dr);
    vloc[0] = 1.0 - 2.0 * ze2 / std::sqrt(pi);
    for (int i = 1; i < mesh; ++i)
    {
        const double r = i * dr;
        radii[i] = r;
        vloc[i] = std::exp(-r * r) - ze2 * std::erf(r) / r;
    }

    const double g2[] = {0.0, 0.5, 2.0};
    const pw::ReciprocalShells shells{3, g2, 2.0, true};
    std::array<double, 3> result{};
    pw::vloc_of_g(mesh, rab.data(), radii.data(), vloc.data(), charge, shells, volume, result.data());
    const double gaussian = pi * std::sqrt(pi) / volume;
    const double coulomb = ModuleBase::FOUR_PI * ze2 / volume;
    EXPECT_NEAR(gaussian + coulomb / 4.0, result[0], 1e-12);
    EXPECT_NEAR((gaussian - coulomb) * std::exp(-0.25), result[1], 1e-12);
    EXPECT_NEAR((gaussian - coulomb / 4.0) * std::exp(-1.0), result[2], 1e-12);

    const pw::ReciprocalShells nonzero_shells{2, g2 + 1, 2.0, false};
    std::array<double, 2> nonzero{};
    pw::vloc_of_g(mesh, rab.data(), radii.data(), vloc.data(), charge, nonzero_shells, volume, nonzero.data());
    EXPECT_DOUBLE_EQ(result[1], nonzero[0]);
    EXPECT_DOUBLE_EQ(result[2], nonzero[1]);
}
