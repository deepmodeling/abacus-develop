#include "../lowdin_pdos.h"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <vector>

TEST(LowdinPdos, OrthonormalComplexStates)
{
    const std::vector<std::complex<double>> overlap = {1.0, 0.0, 0.0, 1.0};
    const std::complex<double> imaginary(0.0, 0.5);
    const double root = std::sqrt(0.75);
    const std::vector<std::complex<double>> projections = {1.0, 0.0, imaginary, root};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 2, 1.0e-10);
    EXPECT_EQ(pdos.rank, 2);
    EXPECT_NEAR(pdos.weights[0], 1.0, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.0, 1.0e-14);
    EXPECT_NEAR(pdos.weights[2], 0.25, 1.0e-14);
    EXPECT_NEAR(pdos.weights[3], 0.75, 1.0e-14);
}

TEST(LowdinPdos, NonorthogonalOrbitalsHaveAnalyticLowdinWeights)
{
    // Phi_1 = e_1, Phi_2 = 0.6 e_1 + 0.8 e_2; Psi = e_1.
    // Symmetric orthogonalization gives q = (sqrt(0.9), sqrt(0.1)).
    const std::vector<std::complex<double>> overlap = {1.0, 0.6, 0.6, 1.0};
    const std::vector<std::complex<double>> projections = {1.0, 0.6};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_NEAR(pdos.weights[0], 0.9, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.1, 1.0e-14);
    EXPECT_NEAR(pdos.weights[0] + pdos.weights[1], 1.0, 1.0e-14);
}

TEST(LowdinPdos, ComplexHermitianMetricUsesConjugateTranspose)
{
    const std::complex<double> off_diagonal(0.0, 0.6);
    const std::vector<std::complex<double>> overlap = {1.0, -off_diagonal, off_diagonal, 1.0};
    const std::vector<std::complex<double>> projections = {1.0, -off_diagonal};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_NEAR(pdos.weights[0], 0.9, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.1, 1.0e-14);
}

TEST(LowdinPdos, IncompleteSubspaceKeepsMissingNorm)
{
    const std::vector<std::complex<double>> overlap(1, 1.0);
    const double coefficient = 1.0 / std::sqrt(2.0);
    const std::vector<std::complex<double>> projections(1, coefficient);
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 1, 1, 1.0e-10);
    EXPECT_NEAR(pdos.weights[0], 0.5, 1.0e-14);
}

TEST(LowdinPdos, RedundantOrbitalsDoNotDoubleCount)
{
    const std::vector<std::complex<double>> overlap(4, 1.0);
    const std::vector<std::complex<double>> projections(2, 1.0);
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_EQ(pdos.rank, 1);
    EXPECT_NEAR(pdos.weights[0], 0.5, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.5, 1.0e-14);
}

TEST(LowdinPdos, FinitePwNormalizationRemovesRadialScale)
{
    // The preceding nonorthogonal orbitals scaled by 2 and 3.
    const std::vector<std::complex<double>> overlap = {4.0, 3.6, 3.6, 9.0};
    const std::vector<std::complex<double>> projections = {2.0, 1.8};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_NEAR(pdos.weights[0], 0.9, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.1, 1.0e-14);
}

TEST(LowdinPdos, NearLinearDependenceIsTruncated)
{
    const double s = 1.0 - 1.0e-12;
    const std::vector<std::complex<double>> overlap = {1.0, s, s, 1.0};
    const std::vector<std::complex<double>> projections = {1.0, s};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_EQ(pdos.rank, 1);
    EXPECT_NEAR(pdos.weights[0] + pdos.weights[1], 0.5 * (1.0 + s), 1.0e-14);
}

TEST(LowdinPdos, AtomicBlochGaugeDoesNotChangeOrbitalWeights)
{
    const double angle = 0.734;
    const std::complex<double> phase(std::cos(angle), std::sin(angle));
    // Multiplying Phi_2 by a unit phase transforms S and B covariantly.
    const std::complex<double> off_diagonal = 0.6 * phase;
    const std::vector<std::complex<double>> overlap = {1.0, std::conj(off_diagonal), off_diagonal, 1.0};
    const std::vector<std::complex<double>> projections = {1.0, std::conj(off_diagonal)};
    const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, 2, 1, 1.0e-10);
    EXPECT_NEAR(pdos.weights[0], 0.9, 1.0e-14);
    EXPECT_NEAR(pdos.weights[1], 0.1, 1.0e-14);
}
