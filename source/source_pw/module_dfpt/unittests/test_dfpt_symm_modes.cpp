#include "source_base/constants.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <map>
#include <numeric>
#include <vector>

namespace
{

int fft_index(int value, int n) { return (value % n + n) % n; }

bool lattice_translation(const ModuleBase::Vector3<double> &value)
{
    const double dx = value.x - std::round(value.x);
    const double dy = value.y - std::round(value.y);
    const double dz = value.z - std::round(value.z);
    return std::abs(dx) < 1.0e-12 && std::abs(dy) < 1.0e-12 && std::abs(dz) < 1.0e-12;
}

} // namespace

TEST(DFPTModeImages, FccGaussianDisplacementsAreFixedByTheSpaceGroup)
{
    // Independent oracle: translate a spherical Gaussian at each diamond
    // site and differentiate its Fourier coefficients with respect to a
    // CARTESIAN atomic displacement. This exercises the production row
    // convention x' = x*S+t on a nonorthogonal lattice, all atom swaps,
    // fractional translations and non-self-inverse rotations together.
    const ModuleBase::Matrix3 lat(0.0, 0.5, 0.5, 0.5, 0.0, 0.5, 0.5, 0.5, 0.0);
    const ModuleBase::Matrix3 inv_lat = lat.Inverse();
    const ModuleBase::Matrix3 reciprocal = inv_lat.Transpose();
    const ModuleBase::Vector3<double> tau(0.25, 0.25, 0.25);
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    const int permutations[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}};
    std::vector<ModuleBase::Matrix3> rotations;
    std::vector<ModuleBase::Vector3<double>> translations;
    std::vector<std::vector<int>> atom_images;
    for (int p = 0; p < 6; ++p)
    {
        for (int signs = 0; signs < 8; ++signs)
        {
            double entries[9] = {};
            for (int row = 0; row < 3; ++row)
            {
                entries[3 * row + permutations[p][row]] = (signs & (1 << row)) ? -1.0 : 1.0;
            }
            const ModuleBase::Matrix3 cart(
                entries[0], entries[1], entries[2], entries[3], entries[4], entries[5], entries[6], entries[7],
                entries[8]);
            const ModuleBase::Matrix3 direct = lat * cart.Transpose() * inv_lat;
            const ModuleBase::Vector3<double> rotated_tau = tau * direct;
            const ModuleBase::Vector3<double> first_difference = rotated_tau - tau;
            const bool preserves_atoms = lattice_translation(first_difference);
            const ModuleBase::Vector3<double> translation = preserves_atoms ? zero : tau;
            const ModuleBase::Vector3<double> second_image = rotated_tau + translation;
            const ModuleBase::Vector3<double> expected_second = preserves_atoms ? tau : zero;
            const ModuleBase::Vector3<double> second_difference = second_image - expected_second;
            EXPECT_TRUE(lattice_translation(second_difference));
            rotations.push_back(direct);
            translations.push_back(translation);
            const std::vector<int> images = preserves_atoms ? std::vector<int>{0, 1} : std::vector<int>{1, 0};
            atom_images.push_back(images);
        }
    }
    const int nops = static_cast<int>(rotations.size());
    const int nat = 2;
    const std::vector<ModuleDFPT::ModeOpImage> ops =
        ModuleDFPT::build_mode_images(lat, rotations.data(), translations.data(), atom_images, nops, nat);
    ASSERT_EQ(ops.size(), 48u);
    const int n = 9;
    const int ngrid = n * n * n;
    std::vector<int> mapping(ngrid);
    std::iota(mapping.begin(), mapping.end(), 0);
    std::vector<std::vector<std::complex<double>>> response(6, std::vector<std::complex<double>>(ngrid));
    for (int ix = 0; ix < n; ++ix)
    {
        const int gx = ix <= n / 2 ? ix : ix - n;
        for (int iy = 0; iy < n; ++iy)
        {
            const int gy = iy <= n / 2 ? iy : iy - n;
            for (int iz = 0; iz < n; ++iz)
            {
                const int gz = iz <= n / 2 ? iz : iz - n;
                const ModuleBase::Vector3<double> miller(gx, gy, gz);
                const ModuleBase::Vector3<double> gcart = miller * reciprocal;
                const double g2 = gcart.norm2();
                if (g2 > 12.0)
                {
                    continue;
                }
                const int index = (ix * n + iy) * n + iz;
                for (int atom = 0; atom < nat; ++atom)
                {
                    const double argument = -ModuleBase::TWO_PI * atom * (miller * tau);
                    const double exponent = -0.2 * g2;
                    const double radial = std::exp(exponent);
                    const std::complex<double> gaussian = std::polar(radial, argument);
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        response[3 * atom + direction][index] = std::complex<double>(0.0, -gcart[direction]) * gaussian;
                    }
                }
            }
        }
    }
    std::vector<std::vector<std::complex<double>>> projected;
    ModuleDFPT::project_drho_modes(response, ops, projected, mapping.data(), n, n, n, n, n, n);
    ASSERT_EQ(projected.size(), response.size());
    double error = 0.0;
    for (int mode = 0; mode < 6; ++mode)
    {
        for (int ig = 0; ig < ngrid; ++ig)
        {
            const double difference = std::abs(projected[mode][ig] - response[mode][ig]);
            error = std::max(error, difference);
        }
    }
    EXPECT_LT(error, 1.0e-12);
}

TEST(DFPTRhogRotate, NegativeEdgeHarmonicUsesItsSignedMillerIndex)
{
    const int n = 7;
    const int ngrid = n * n * n;
    std::vector<int> mapping(ngrid);
    std::iota(mapping.begin(), mapping.end(), 0);
    std::vector<std::complex<double>> input(ngrid);
    std::vector<std::complex<double>> output(ngrid);
    const int source_x = fft_index(-3, n);
    const int source = source_x * n * n;
    const int target = 3 * n * n;
    input[source] = std::complex<double>(0.3, -0.7);
    const ModuleBase::Matrix3 inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    const ModuleBase::Vector3<double> translation(0.25, 0.0, 0.0);
    ModuleSymmetry::Symmetry::rhog_rotate_one(
        input.data(), output.data(), mapping.data(), n, n, n, n, n, n, inversion, translation);
    const double argument = -ModuleBase::TWO_PI * 3.0 * translation.x;
    const std::complex<double> expected = input[source] * std::polar(1.0, argument);
    const double error = std::abs(output[target] - expected);
    EXPECT_NEAR(error, 0.0, 1.0e-12);
}

TEST(DFPTModeImages, IncompleteAtomMapIsRejected)
{
    const ModuleBase::Matrix3 identity;
    const ModuleBase::Vector3<double> zero;
    const std::vector<std::vector<int>> images = {{0}};
    const std::vector<ModuleDFPT::ModeOpImage> ops =
        ModuleDFPT::build_mode_images(identity, &identity, &zero, images, 1, 2);
    EXPECT_TRUE(ops.empty());
}

TEST(DFPTModeImages, NonPermutationAtomMapIsRejected)
{
    const ModuleBase::Matrix3 identity;
    const ModuleBase::Vector3<double> zero;
    const std::vector<std::vector<int>> images = {{0, 0}};
    const std::vector<ModuleDFPT::ModeOpImage> ops =
        ModuleDFPT::build_mode_images(identity, &identity, &zero, images, 1, 2);
    EXPECT_TRUE(ops.empty());
}

TEST(DFPTGammaSampling, DistinguishesTimeReversalFromSpatialReduction)
{
    typedef std::map<int, ModuleBase::Vector3<double>> KStar;
    std::vector<KStar> stars;
    const bool tr_only = ModuleDFPT::has_gamma_tr_reduction(0, 0, 27, 14, stars);
    const bool full_mesh = ModuleDFPT::has_gamma_tr_reduction(0, 0, 8, 8, stars);
    const bool explicit_full = ModuleDFPT::has_gamma_tr_reduction(0, 0, 0, 27, stars);
    EXPECT_TRUE(tr_only);
    EXPECT_FALSE(full_mesh);
    EXPECT_FALSE(explicit_full);

    stars.resize(1);
    stars[0][0] = ModuleBase::Vector3<double>(0.125, 0.25, 0.0);
    stars[0][1] = ModuleBase::Vector3<double>(-0.125, -0.25, 0.0);
    const bool c1_tr = ModuleDFPT::has_gamma_tr_reduction(1, 1, 27, 14, stars);
    const bool spatial_only = ModuleDFPT::has_gamma_tr_reduction(1, 2, 27, 14, stars);
    const bool disabled = ModuleDFPT::has_gamma_tr_reduction(-1, 1, 27, 14, stars);
    EXPECT_TRUE(c1_tr);
    EXPECT_FALSE(spatial_only);
    EXPECT_FALSE(disabled);

    stars[0].erase(1);
    stars[0][0] = ModuleBase::Vector3<double>(0.5, 0.0, 0.0);
    const bool self_inverse = ModuleDFPT::has_gamma_tr_reduction(1, 1, 1, 1, stars);
    EXPECT_FALSE(self_inverse);
}

TEST(DFPTGammaMatrix, TimeReversalOnlyPreservesOrbitAndSelfPointWeights)
{
    const std::complex<double> representatives[3][3] = {
        {{1, 0}, {-2, 0}, {3, 0}}, {{1, 2}, {-3, 1}, {2, -1}}, {{-2, 1}, {1, -1}, {4, 2}}};
    const int orbit_sizes[3] = {1, 2, 4};
    ModuleBase::ComplexMatrix reduced(3, 3, true);
    ModuleBase::ComplexMatrix full(3, 3, true);
    for (int orbit = 0; orbit < 3; ++orbit)
    {
        const double weight = orbit_sizes[orbit] / 7.0;
        for (int row = 0; row < 3; ++row)
        {
            for (int col = 0; col < 3; ++col)
            {
                const std::complex<double> value = representatives[orbit][row] * std::conj(representatives[orbit][col]);
                reduced(row, col) += weight * value;
                for (int member = 0; member < orbit_sizes[orbit]; ++member)
                {
                    const std::complex<double> partner = member % 2 == 0 ? value : std::conj(value);
                    full(row, col) += partner / 7.0;
                }
            }
        }
    }
    std::vector<ModuleDFPT::ModeOpImage> identity(1);
    identity[0].image_atom = {0};
    ModuleDFPT::reconstruct_gamma_matrix(identity, reduced);
    for (int row = 0; row < 3; ++row)
    {
        for (int col = 0; col < 3; ++col)
        {
            EXPECT_NEAR(std::abs(reduced(row, col) - full(row, col)), 0.0, 1e-13);
            EXPECT_DOUBLE_EQ(reduced(row, col).imag(), 0.0);
        }
    }
}

TEST(DFPTGammaMatrix, CompletesTheCyclicKStarAndTimeReversal)
{
    // A representative contributes the rank-one tensor v*v^dagger with
    // v=(1,2i,3). Its three C3 star members have vectors (1,2i,3),
    // (3,1,2i), (2i,3,1). Adding their TR conjugates gives diagonal
    // (1+4+9)/3 and every off-diagonal equal to 1, independently of
    // arbitrary phases of the representative v.
    const ModuleBase::Matrix3 cyclic(0, 0, 1, 1, 0, 0, 0, 1, 0);
    const std::complex<double> amplitudes[3] = {{1, 0}, {0, 2}, {3, 0}};
    ModuleBase::ComplexMatrix matrix(3, 3, true);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            matrix(i, j) = amplitudes[i] * std::conj(amplitudes[j]);
        }
    }
    std::vector<ModuleDFPT::ModeOpImage> ops(3);
    ops[0].rot_cart = ModuleBase::Matrix3();
    ops[1].rot_cart = cyclic;
    ops[2].rot_cart = cyclic * cyclic;
    for (ModuleDFPT::ModeOpImage &op : ops)
    {
        op.image_atom = {0};
    }
    ModuleDFPT::reconstruct_gamma_matrix(ops, matrix);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const double expected = i == j ? 14.0 / 3.0 : 1.0;
            EXPECT_NEAR(matrix(i, j).real(), expected, 1.0e-12);
            EXPECT_EQ(matrix(i, j).imag(), 0.0);
        }
    }
}

TEST(DFPTGammaMatrix, AtomExchangeCreditsBothDisplacementIndices)
{
    ModuleBase::ComplexMatrix matrix(6, 6, true);
    for (int direction = 0; direction < 3; ++direction)
    {
        matrix(direction, direction) = 2.0;
        matrix(direction + 3, direction + 3) = 6.0;
        matrix(direction, direction + 3) = 1.0;
        matrix(direction + 3, direction) = 1.0;
    }
    std::vector<ModuleDFPT::ModeOpImage> ops(2);
    ops[0].rot_cart = ModuleBase::Matrix3();
    ops[0].image_atom = {0, 1};
    ops[1].rot_cart = ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    ops[1].image_atom = {1, 0};
    ModuleDFPT::reconstruct_gamma_matrix(ops, matrix);
    for (int direction = 0; direction < 3; ++direction)
    {
        EXPECT_EQ(matrix(direction, direction).real(), 4.0);
        EXPECT_EQ(matrix(direction + 3, direction + 3).real(), 4.0);
        EXPECT_EQ(matrix(direction, direction + 3).real(), 1.0);
        EXPECT_EQ(matrix(direction + 3, direction).real(), 1.0);
    }
    const ModuleBase::ComplexMatrix reference = matrix;
    ModuleDFPT::reconstruct_gamma_matrix(ops, matrix);
    for (int i = 0; i < 6; ++i)
    {
        for (int j = 0; j < 6; ++j)
        {
            EXPECT_EQ(matrix(i, j), reference(i, j));
        }
    }
}

TEST(DFPTGammaMatrix, ThreeAtomCycleKeepsTheForwardModeAction)
{
    // The invariant displacement vector has site values (1,2,3),
    // (3,1,2), (2,3,1). Its outer product retains anisotropic site blocks.
    // Rotating backwards while advancing the atom cycle would destroy it.
    const double displacement[9] = {1, 2, 3, 3, 1, 2, 2, 3, 1};
    ModuleBase::ComplexMatrix matrix(9, 9, true);
    for (int row = 0; row < 9; ++row)
    {
        for (int column = 0; column < 9; ++column)
        {
            matrix(row, column) = displacement[row] * displacement[column];
        }
    }
    const ModuleBase::ComplexMatrix reference = matrix;
    const ModuleBase::Matrix3 forward(0, 0, 1, 1, 0, 0, 0, 1, 0);
    std::vector<ModuleDFPT::ModeOpImage> ops(3);
    ops[0].rot_cart = ModuleBase::Matrix3();
    ops[1].rot_cart = forward;
    ops[2].rot_cart = forward * forward;
    ops[0].image_atom = {0, 1, 2};
    ops[1].image_atom = {1, 2, 0};
    ops[2].image_atom = {2, 0, 1};
    ModuleDFPT::reconstruct_gamma_matrix(ops, matrix);
    for (int row = 0; row < 9; ++row)
    {
        for (int column = 0; column < 9; ++column)
        {
            const double error = std::abs(matrix(row, column) - reference(row, column));
            EXPECT_LT(error, 1.0e-12);
        }
    }
}
