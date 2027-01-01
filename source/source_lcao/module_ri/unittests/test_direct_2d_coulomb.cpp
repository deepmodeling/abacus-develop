#include "../direct_2d_coulomb.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <string>
#include <vector>

#include <gtest/gtest.h>

namespace
{
double relative_frobenius(const Direct2dCoulomb::DenseMatrix& lhs,
                          const Direct2dCoulomb::DenseMatrix& rhs)
{
    EXPECT_EQ(lhs.dimension, rhs.dimension);
    double numerator = 0.0;
    double denominator = 0.0;
    for (std::size_t i = 0; i < lhs.values.size(); ++i)
    {
        numerator += std::norm(lhs.values[i] - rhs.values[i]);
        denominator += std::norm(rhs.values[i]);
    }
    return std::sqrt(numerator / denominator);
}

void expect_positive_quadratic_forms(const Direct2dCoulomb::DenseMatrix& matrix)
{
    const std::vector<std::vector<std::complex<double>>> probes = {
        {{1.0, 0.0}, {0.0, 0.0}},
        {{0.0, 0.0}, {1.0, 0.0}},
        {{1.0, 0.0}, {1.0, 0.0}},
        {{1.0, 0.0}, {0.0, 1.0}},
        {{0.25, -0.75}, {-0.4, 0.2}},
    };
    for (const std::vector<std::complex<double>>& vector : probes)
    {
        std::complex<double> value = 0.0;
        for (std::size_t i = 0; i < matrix.dimension; ++i)
        {
            for (std::size_t j = 0; j < matrix.dimension; ++j)
            {
                value += std::conj(vector[i]) * matrix(i, j) * vector[j];
            }
        }
        EXPECT_LT(std::abs(value.imag()), 1.0e-11);
        EXPECT_GT(value.real(), -1.0e-11);
    }
}

ModuleBase::Matrix3 test_reciprocal()
{
    ModuleBase::Matrix3 reciprocal;
    reciprocal.e11 = 1.0;
    reciprocal.e22 = 1.0;
    reciprocal.e33 = 0.1;
    return reciprocal;
}

std::vector<Direct2dCoulomb::BasisFunction> test_basis(std::vector<double>& radial_s,
                                                       std::vector<double>& radial_p)
{
    const std::size_t radial_size = 1201;
    const double dk = 0.01;
    radial_s.resize(radial_size);
    radial_p.resize(radial_size);
    for (std::size_t i = 0; i < radial_size; ++i)
    {
        const double k = dk * static_cast<double>(i);
        radial_s[i] = std::exp(-0.3 * k * k);
        radial_p[i] = k * std::exp(-0.25 * k * k);
    }
    return {{{0, dk, radial_s.data(), radial_s.size()}, 0, 0, {0.0, 0.0, 0.0}},
            {{1, dk, radial_p.data(), radial_p.size()}, 0, 1, {0.17, 0.11, 0.23}}};
}
} // namespace

TEST(Direct2dCoulomb, GaussLegendreQuadratureIntegratesAConstant)
{
    const std::vector<Direct2dCoulomb::QuadratureNode> quadrature
        = Direct2dCoulomb::gauss_legendre_interval(32, -3.0, 3.0);
    double weight_sum = 0.0;
    for (const Direct2dCoulomb::QuadratureNode& node : quadrature)
    {
        EXPECT_GT(node.weight_bohr, 0.0);
        weight_sum += node.weight_bohr;
    }
    EXPECT_NEAR(weight_sum, 6.0, 1.0e-13);
}

TEST(Direct2dCoulomb, ReciprocalLinesStayInTheSlabPlane)
{
    const ModuleBase::Matrix3 reciprocal = test_reciprocal();
    const ModuleBase::Vector3<double> q_direct(0.125, 0.0, 0.0);
    const std::vector<Direct2dCoulomb::ReciprocalLine2D> lines
        = Direct2dCoulomb::enumerate_reciprocal_lines(reciprocal, q_direct, 1.0, 36.0);
    ASSERT_FALSE(lines.empty());
    for (const Direct2dCoulomb::ReciprocalLine2D& line : lines)
    {
        EXPECT_LT(std::abs(line.q_plus_g_parallel_cart.z), 1.0e-15);
        EXPECT_GT(line.kz_max_bohr, 0.0);
    }
}

TEST(Direct2dCoulomb, KzQuadratureOrderControlsConvergence)
{
    const ModuleBase::Matrix3 reciprocal = test_reciprocal();
    const ModuleBase::Vector3<double> q_direct(0.125, 0.0, 0.0);
    const std::vector<Direct2dCoulomb::ReciprocalLine2D> lines
        = Direct2dCoulomb::enumerate_reciprocal_lines(reciprocal, q_direct, 1.0, 36.0);
    std::vector<double> radial_s;
    std::vector<double> radial_p;
    const std::vector<Direct2dCoulomb::BasisFunction> basis = test_basis(radial_s, radial_p);

    const std::vector<Direct2dCoulomb::MixedFourierPoint> points64
        = Direct2dCoulomb::expand_mixed_fourier_points(lines, 1.0, 64);
    const std::vector<Direct2dCoulomb::MixedFourierPoint> points128
        = Direct2dCoulomb::expand_mixed_fourier_points(lines, 1.0, 128);
    const std::vector<Direct2dCoulomb::MixedFourierPoint> points256
        = Direct2dCoulomb::expand_mixed_fourier_points(lines, 1.0, 256);
    const Direct2dCoulomb::Result matrix64
        = Direct2dCoulomb::build_gram_matrix(basis, points64, 100.0, 10.0, 1.0);
    const Direct2dCoulomb::Result matrix128
        = Direct2dCoulomb::build_gram_matrix(basis, points128, 100.0, 10.0, 1.0);
    const Direct2dCoulomb::Result matrix256
        = Direct2dCoulomb::build_gram_matrix(basis, points256, 100.0, 10.0, 1.0);
    EXPECT_LT(matrix128.hermitian_residual, 1.0e-12);
    expect_positive_quadratic_forms(matrix128.matrix);
    EXPECT_LT(relative_frobenius(matrix128.matrix, matrix256.matrix), 2.0e-10);
    EXPECT_LT(relative_frobenius(matrix64.matrix, matrix256.matrix), 2.0e-6);
}

TEST(Direct2dCoulomb, GammaPlaneReproducesTheMassiddaAverage)
{
    const std::array<int, 3> nmp{12, 12, 1};
    const double massidda_chi = 3.25;
    const std::vector<Direct2dCoulomb::InPlaneQuadraturePoint> gamma_plane
        = Direct2dCoulomb::gamma_plane_quadrature(test_reciprocal(), 1.0, nmp, 8, massidda_chi);
    ASSERT_FALSE(gamma_plane.empty());
    double gamma_weight_sum = 0.0;
    double gamma_inverse_q_average = 0.0;
    for (const Direct2dCoulomb::InPlaneQuadraturePoint& node : gamma_plane)
    {
        EXPECT_GT(node.weight, 0.0);
        EXPECT_GT(node.q_bohr, 0.0);
        gamma_weight_sum += node.weight;
        gamma_inverse_q_average += node.weight / node.q_bohr;
    }
    EXPECT_NEAR(gamma_weight_sum, 1.0, 2.0e-14);
    EXPECT_NEAR(gamma_inverse_q_average, massidda_chi, 2.0e-13);
}

TEST(Direct2dCoulomb, MethodMetadataIsDeterministic)
{
    Direct2dCoulomb::MethodMetadata metadata;
    metadata.method = "direct_mixed_fourier";
    metadata.ecut_ry = 110.0;
    metadata.kz_order = 64;
    metadata.gamma_order = 8;
    const std::string formatted = Direct2dCoulomb::format_method_metadata(metadata);
    const std::string expected_metadata =
        "# ABACUS reader-v1 strict 2D Coulomb method\n"
        "version = 1\n"
        "method = direct_mixed_fourier\n"
        "ecut_ry = 110\n"
        "kz_order = 64\n"
        "gamma_order = 8\n";
    EXPECT_EQ(formatted, expected_metadata);
}

TEST(Direct2dCoulomb, AtomIndicesAreContiguousByAtom)
{
    const std::vector<int> atom_types = {0, 0, 1};
    const std::vector<std::vector<std::size_t>> traversal = {{1, 0}, {0}};
    const std::vector<std::size_t> indices
        = Direct2dCoulomb::atom_global_indices(atom_types, traversal);
    const std::vector<std::size_t> expected = {1, 0, 3, 2, 4};
    EXPECT_EQ(indices, expected);
    std::vector<std::size_t> sorted = indices;
    std::sort(sorted.begin(), sorted.end());
    for (std::size_t i = 0; i < sorted.size(); ++i)
    {
        EXPECT_EQ(sorted[i], i);
    }
}
