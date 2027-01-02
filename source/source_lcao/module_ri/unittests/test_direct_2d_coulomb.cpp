#include "../direct_2d_coulomb_detail.h"

#include "source_base/constants.h"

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

TEST(Direct2dCoulomb, GammaQDirectReducesReciprocalLatticeVectors)
{
    EXPECT_TRUE(Direct2dCoulomb::is_gamma_q_direct({0.0, 0.0, 0.0}));
    EXPECT_TRUE(Direct2dCoulomb::is_gamma_q_direct({1.0, 0.0, 0.0}));
    EXPECT_TRUE(Direct2dCoulomb::is_gamma_q_direct({-2.0, 3.0, 0.0}));
    EXPECT_FALSE(Direct2dCoulomb::is_gamma_q_direct({0.25, 0.0, 0.0}));
    EXPECT_FALSE(Direct2dCoulomb::is_gamma_q_direct({1.0, 0.0, 0.1}));
}

TEST(Direct2dCoulomb, ReciprocalLineOrderingIsTransitive)
{
    Direct2dCoulomb::ReciprocalLine2D first;
    Direct2dCoulomb::ReciprocalLine2D second;
    Direct2dCoulomb::ReciprocalLine2D third;
    first.k_parallel_bohr = 1.0;
    second.k_parallel_bohr = 1.0 + 7.0e-15;
    third.k_parallel_bohr = 1.0 + 14.0e-15;
    first.g_direct = {2, 0};
    second.g_direct = {1, 0};
    third.g_direct = {0, 0};
    // Adjacent lengths differ by less than a tolerance tie-break would allow.
    // Exact comparison keeps the ordering transitive for these three lines.
    EXPECT_TRUE(Direct2dCoulomb::detail::reciprocal_line_less(first, second));
    EXPECT_TRUE(Direct2dCoulomb::detail::reciprocal_line_less(second, third));
    EXPECT_TRUE(Direct2dCoulomb::detail::reciprocal_line_less(first, third));
    EXPECT_FALSE(Direct2dCoulomb::detail::reciprocal_line_less(second, first));
    EXPECT_FALSE(Direct2dCoulomb::detail::reciprocal_line_less(first, first));

    Direct2dCoulomb::ReciprocalLine2D tie = first;
    tie.g_direct = {0, 0};
    EXPECT_TRUE(Direct2dCoulomb::detail::reciprocal_line_less(tie, first));
}

namespace
{
std::vector<Direct2dCoulomb::MixedFourierPoint> gamma_zero_line_points()
{
    const std::array<int, 3> nmp{2, 2, 1};
    const std::vector<Direct2dCoulomb::InPlaneQuadraturePoint> plane
        = Direct2dCoulomb::gamma_plane_quadrature(test_reciprocal(), 1.0, nmp, 4, 3.25);
    return Direct2dCoulomb::expand_gamma_zero_line(plane, 1.0, 36.0, 8);
}

std::vector<Direct2dCoulomb::BasisFunction> two_s_basis(std::vector<double>& radial,
                                                        const double x0,
                                                        const double x1)
{
    radial.assign(200, 1.0);
    const Direct2dCoulomb::RadialTable table{0, 1.0, radial.data(), radial.size()};
    return {{table, 0, 0, {x0, 0.0, 0.5}}, {table, 0, 1, {x1, 0.0, 0.5}}};
}
} // namespace

TEST(Direct2dCoulomb, GammaZeroLineKeepsKzPhaseOnly)
{
    const std::vector<Direct2dCoulomb::MixedFourierPoint> points = gamma_zero_line_points();
    ASSERT_FALSE(points.empty());
    for (const Direct2dCoulomb::MixedFourierPoint& mixed : points)
    {
        EXPECT_GT(std::abs(mixed.point.q_plus_g_cart.x) + std::abs(mixed.point.q_plus_g_cart.y), 0.0);
        EXPECT_DOUBLE_EQ(mixed.point.bloch_cart.x, 0.0);
        EXPECT_DOUBLE_EQ(mixed.point.bloch_cart.y, 0.0);
        EXPECT_DOUBLE_EQ(mixed.point.bloch_cart.z, mixed.point.q_plus_g_cart.z);
    }
}

TEST(Direct2dCoulomb, WrappedTranslationsKeepGammaMatrixUnchanged)
{
    const std::vector<Direct2dCoulomb::MixedFourierPoint> points = gamma_zero_line_points();
    std::vector<double> radial_a;
    std::vector<double> radial_b;
    // Both sets describe the same pair of s centers separated by 0.2; the
    // second set wraps one center across the cell boundary.
    const std::vector<Direct2dCoulomb::BasisFunction> basis_a = two_s_basis(radial_a, 0.1, 0.3);
    const std::vector<Direct2dCoulomb::BasisFunction> basis_b = two_s_basis(radial_b, 0.9, 0.1);
    const Direct2dCoulomb::Result matrix_a
        = Direct2dCoulomb::build_gram_matrix(basis_a, points, 100.0, 10.0, 1.0);
    const Direct2dCoulomb::Result matrix_b
        = Direct2dCoulomb::build_gram_matrix(basis_b, points, 100.0, 10.0, 1.0);
    EXPECT_LT(relative_frobenius(matrix_a.matrix, matrix_b.matrix), 1.0e-13);
}

TEST(Direct2dCoulomb, GramMatrixMatchesAnIndependentSum)
{
    const std::vector<Direct2dCoulomb::MixedFourierPoint> points = gamma_zero_line_points();
    std::vector<double> radial;
    const std::vector<Direct2dCoulomb::BasisFunction> basis = two_s_basis(radial, 0.1, 0.3);
    const double omega = 100.0;
    const double lz_bohr = 10.0;
    const double alpha = 1.0;
    const Direct2dCoulomb::Result result
        = Direct2dCoulomb::build_gram_matrix(basis, points, omega, lz_bohr, alpha);
    std::vector<std::vector<std::complex<double>>> expected(
        basis.size(), std::vector<std::complex<double>>(basis.size(), {0.0, 0.0}));
    for (const Direct2dCoulomb::MixedFourierPoint& mixed : points)
    {
        const std::vector<std::complex<double>> rho
            = Direct2dCoulomb::fourier_coefficients(basis, mixed.point, omega);
        const double continuum_weight = mixed.kz_weight_bohr * lz_bohr / ModuleBase::TWO_PI;
        const double scale = std::sqrt(alpha * ModuleBase::FOUR_PI * continuum_weight
                                       / (mixed.point.k_bohr * mixed.point.k_bohr));
        for (std::size_t i = 0; i < basis.size(); ++i)
        {
            for (std::size_t j = 0; j < basis.size(); ++j)
            {
                expected[i][j] += scale * scale * std::conj(rho[i]) * rho[j];
            }
        }
    }
    double largest = 0.0;
    for (std::size_t i = 0; i < basis.size(); ++i)
    {
        for (std::size_t j = 0; j < basis.size(); ++j)
        {
            largest = std::max(largest, std::abs(result.matrix(i, j) - expected[i][j]));
        }
    }
    EXPECT_LT(largest, 1.0e-10);
}
