#include "source_base/constants.h"
#include "source_pw/module_dfpt/dfpt_symm_q.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace
{
typedef std::vector<std::vector<std::complex<double>>> Modes;

bool integer_vector(const ModuleBase::Vector3<double> &value)
{
    return std::abs(value.x - std::round(value.x)) < 1e-10 && std::abs(value.y - std::round(value.y)) < 1e-10 &&
           std::abs(value.z - std::round(value.z)) < 1e-10;
}

std::vector<ModuleDFPT::ModeOpImage> diamond_group(const ModuleBase::Matrix3 &lat)
{
    const ModuleBase::Matrix3 inverse = lat.Inverse();
    const ModuleBase::Vector3<double> tau(0.25, 0.25, 0.25);
    const int permutations[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {1, 0, 2}, {2, 1, 0}};
    std::vector<ModuleBase::Matrix3> direct;
    std::vector<ModuleBase::Vector3<double>> translations;
    std::vector<std::vector<int>> images;
    for (int p = 0; p < 6; ++p)
    {
        for (int signs = 0; signs < 8; ++signs)
        {
            double entries[9] = {};
            for (int row = 0; row < 3; ++row)
            {
                entries[3 * row + permutations[p][row]] = signs & (1 << row) ? -1.0 : 1.0;
            }
            const ModuleBase::Matrix3 rotation(
                entries[0], entries[1], entries[2], entries[3], entries[4], entries[5], entries[6], entries[7],
                entries[8]);
            const ModuleBase::Matrix3 operation = lat * rotation.Transpose() * inverse;
            const ModuleBase::Vector3<double> difference = tau * operation - tau;
            const bool fixed = integer_vector(difference);
            direct.push_back(operation);
            const ModuleBase::Vector3<double> translation = fixed ? ModuleBase::Vector3<double>() : tau;
            translations.push_back(translation);
            const std::vector<int> permutation = fixed ? std::vector<int>{0, 1} : std::vector<int>{1, 0};
            images.push_back(permutation);
        }
    }
    const int nops = static_cast<int>(direct.size());
    const int nat = 2;
    return ModuleDFPT::build_mode_images(lat, direct.data(), translations.data(), images, nops, nat);
}

std::vector<ModuleBase::Vector3<int>> harmonics(const ModuleBase::Matrix3 &lat, const ModuleBase::Vector3<double> &q)
{
    // A physical |q+G| sphere is closed, unlike a sphere centered on G=0
    // at a zone boundary. Enumerate independently of the production map.
    const ModuleBase::Matrix3 reciprocal = lat.Inverse().Transpose();
    std::vector<ModuleBase::Vector3<int>> millers;
    for (int x = -6; x <= 6; ++x)
    {
        for (int y = -6; y <= 6; ++y)
        {
            for (int z = -6; z <= 6; ++z)
            {
                const ModuleBase::Vector3<double> wave = (ModuleBase::Vector3<double>(x, y, z) + q) * reciprocal;
                if (wave.norm2() < 12.0 + 1e-10)
                {
                    millers.push_back(ModuleBase::Vector3<int>(x, y, z));
                }
            }
        }
    }
    return millers;
}

Modes gaussian_derivatives(
    const ModuleBase::Matrix3 &lat,
    const ModuleBase::Vector3<double> &q,
    const std::vector<ModuleBase::Vector3<double>> &atoms,
    const std::vector<ModuleBase::Vector3<int>> &millers)
{
    const ModuleBase::Matrix3 reciprocal = lat.Inverse().Transpose();
    Modes result(3 * atoms.size(), std::vector<std::complex<double>>(millers.size()));
    for (size_t ig = 0; ig < millers.size(); ++ig)
    {
        const ModuleBase::Vector3<double> fraction(millers[ig].x, millers[ig].y, millers[ig].z);
        const ModuleBase::Vector3<double> wave = fraction + q;
        const ModuleBase::Vector3<double> cartesian = wave * reciprocal;
        const double radial = std::exp(-0.2 * cartesian.norm2());
        for (size_t atom = 0; atom < atoms.size(); ++atom)
        {
            const double argument = -ModuleBase::TWO_PI * (wave * atoms[atom]);
            const std::complex<double> value = std::polar(radial, argument);
            for (int direction = 0; direction < 3; ++direction)
            {
                result[3 * atom + direction][ig] = std::complex<double>(0, -cartesian[direction]) * value;
            }
        }
    }
    return result;
}

void expect_same(const Modes &left, const Modes &right)
{
    ASSERT_EQ(left.size(), right.size());
    double error = 0.0;
    for (size_t mode = 0; mode < left.size(); ++mode)
    {
        ASSERT_EQ(left[mode].size(), right[mode].size());
        for (size_t ig = 0; ig < left[mode].size(); ++ig)
        {
            const double difference = std::abs(left[mode][ig] - right[mode][ig]);
            error = std::max(error, difference);
        }
    }
    EXPECT_LT(error, 2e-12);
}
} // namespace

TEST(DFPTQSymmetry, DiamondBoundaryGaussianOracleAndIdempotence)
{
    const ModuleBase::Matrix3 lat(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0);
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond_group(lat);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};
    const std::vector<ModuleBase::Vector3<double>> qpoints = {{0.5, 0, 0}, {0, 0.5, 0.5}, {0.173, 0.277, 0.311}};
    ASSERT_EQ(group.size(), 48u);
    for (const ModuleBase::Vector3<double> &q : qpoints)
    {
        std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
        const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
        ASSERT_FALSE(ops.empty());
        const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
        ASSERT_TRUE(closed);
        const Modes exact = gaussian_derivatives(lat, q, positions, millers);
        Modes projected;
        ModuleDFPT::project_q_drho_modes(exact, ops, projected);
        expect_same(exact, projected);
        Modes arbitrary = exact;
        for (size_t mode = 0; mode < arbitrary.size(); ++mode)
        {
            for (size_t ig = 0; ig < millers.size(); ++ig)
            {
                arbitrary[mode][ig] += std::complex<double>(std::sin(0.31 * mode + ig), std::cos(0.27 * ig - mode));
            }
        }
        Modes once;
        Modes twice;
        ModuleDFPT::project_q_drho_modes(arbitrary, ops, once);
        ModuleDFPT::project_q_drho_modes(once, ops, twice);
        expect_same(once, twice);
        if (q.x == 0.173)
        {
            EXPECT_EQ(ops.size(), 1u); // inversion*TR is not a UNITARY member
            expect_same(arbitrary, once);
        }
    }
}

TEST(DFPTQSymmetry, HalfTranslationCombinesCarrierAndAtomCellPhases)
{
    ModuleDFPT::ModeOpImage identity;
    identity.rot_cart = ModuleBase::Matrix3();
    identity.kg = ModuleBase::Matrix3();
    identity.image_atom = {0, 1};
    ModuleDFPT::ModeOpImage half = identity;
    half.gtrans_frac = ModuleBase::Vector3<double>(0.5, 0, 0);
    half.image_atom = {1, 0};
    const std::vector<ModuleDFPT::ModeOpImage> group = {identity, half};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.5, 0, 0}};
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    const ModuleBase::Matrix3 lat;
    const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
    ASSERT_EQ(ops.size(), 2u);
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
    ASSERT_TRUE(closed);
    EXPECT_NEAR(std::abs(ops[1].density_mode_phase[1] + 1.0), 0, 1e-12);
    const Modes exact = gaussian_derivatives(lat, q, positions, millers);
    Modes projected;
    ModuleDFPT::project_q_drho_modes(exact, ops, projected);
    expect_same(exact, projected);
    Modes arbitrary = exact;
    arbitrary[0][0] += std::complex<double>(1, 2);
    Modes once;
    Modes twice;
    ModuleDFPT::project_q_drho_modes(arbitrary, ops, once);
    ModuleDFPT::project_q_drho_modes(once, ops, twice);
    expect_same(once, twice);
}

TEST(DFPTQSymmetry, HexagonalKUsesMillerRatherThanCartesianRotations)
{
    const double root_three = std::sqrt(3.0);
    const ModuleBase::Matrix3 lat(1, 0, 0, -0.5, 0.5 * root_three, 0, 0, 0, 1.3);
    const ModuleBase::Matrix3 inverse = lat.Inverse();
    std::vector<ModuleBase::Matrix3> direct;
    std::vector<ModuleBase::Vector3<double>> translations(6);
    const std::vector<std::vector<int>> images(6, std::vector<int>{0});
    for (int turn = 0; turn < 6; ++turn)
    {
        const double angle = ModuleBase::TWO_PI * turn / 6;
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        const ModuleBase::Matrix3 cartesian(cosine, -sine, 0, sine, cosine, 0, 0, 0, 1);
        direct.push_back(lat * cartesian.Transpose() * inverse);
    }
    const int nops = 6;
    const int nat = 1;
    const std::vector<ModuleDFPT::ModeOpImage> group =
        ModuleDFPT::build_mode_images(lat, direct.data(), translations.data(), images, nops, nat);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}};
    const ModuleBase::Vector3<double> q(1.0 / 3, 1.0 / 3, 0);
    const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
    ASSERT_EQ(ops.size(), 3u);
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
    ASSERT_TRUE(closed);
    const Modes exact = gaussian_derivatives(lat, q, positions, millers);
    Modes projected;
    ModuleDFPT::project_q_drho_modes(exact, ops, projected);
    expect_same(exact, projected);
}

TEST(DFPTQSymmetry, BilinearKeepsComplexCrossBlocksAndBothAtomPhases)
{
    ModuleDFPT::QModeOp identity;
    identity.spatial.rot_cart = ModuleBase::Matrix3();
    identity.spatial.image_atom = {0, 1};
    identity.density_mode_phase = {1.0, 1.0};
    ModuleDFPT::QModeOp half = identity;
    half.spatial.image_atom = {1, 0};
    half.density_mode_phase = {1.0, -1.0};
    const std::vector<ModuleDFPT::QModeOp> ops = {identity, half};
    ModuleBase::ComplexMatrix matrix(6, 6, true);
    matrix(0, 0) = 2;
    matrix(3, 3) = 6;
    matrix(0, 3) = std::complex<double>(1, 2);
    matrix(3, 0) = std::complex<double>(1, -2);
    ModuleDFPT::reconstruct_q_matrix(ops, matrix);
    EXPECT_EQ(matrix(0, 0), 4.0);
    EXPECT_EQ(matrix(3, 3), 4.0);
    EXPECT_EQ(matrix(0, 3), std::complex<double>(0, 2));
    EXPECT_EQ(matrix(3, 0), std::complex<double>(0, -2));
    const ModuleBase::ComplexMatrix once = matrix;
    ModuleDFPT::reconstruct_q_matrix(ops, matrix);
    for (int row = 0; row < 6; ++row)
    {
        for (int column = 0; column < 6; ++column)
        {
            EXPECT_EQ(matrix(row, column), once(row, column));
        }
    }
}

TEST(DFPTQSymmetry, MissingHarmonicsAndInvalidAtomImagesAreRejected)
{
    const ModuleBase::Matrix3 lat(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0);
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond_group(lat);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
    const std::vector<ModuleBase::Vector3<int>> incomplete = {{0, 0, 0}};
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, incomplete);
    EXPECT_FALSE(closed);
    std::vector<ModuleDFPT::ModeOpImage> invalid(1, group[0]);
    invalid[0].image_atom = {0, 0};
    const ModuleBase::Vector3<double> gamma;
    const std::vector<ModuleDFPT::QModeOp> bad = ModuleDFPT::build_q_mode_images(invalid, positions, gamma, false);
    EXPECT_TRUE(bad.empty());
}

TEST(DFPTQSymmetry, HoneycombKIncludesComplexCellPhasesOnTheSecondAtom)
{
    const double root_three = std::sqrt(3.0);
    const ModuleBase::Matrix3 lat(1, 0, 0, -0.5, 0.5 * root_three, 0, 0, 0, 1.3);
    const ModuleBase::Matrix3 inverse = lat.Inverse();
    std::vector<ModuleBase::Matrix3> direct;
    const std::vector<ModuleBase::Vector3<double>> translations(3);
    const std::vector<std::vector<int>> images(3, std::vector<int>{0, 1});
    for (int turn = 0; turn < 3; ++turn)
    {
        const double angle = ModuleBase::TWO_PI * turn / 3;
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        const ModuleBase::Matrix3 cartesian(cosine, -sine, 0, sine, cosine, 0, 0, 0, 1);
        direct.push_back(lat * cartesian.Transpose() * inverse);
    }
    const int nops = 3;
    const int nat = 2;
    const std::vector<ModuleDFPT::ModeOpImage> group =
        ModuleDFPT::build_mode_images(lat, direct.data(), translations.data(), images, nops, nat);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {1.0 / 3, 2.0 / 3, 0}};
    const ModuleBase::Vector3<double> q(1.0 / 3, 1.0 / 3, 0);
    const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
    ASSERT_EQ(ops.size(), 3u);
    EXPECT_GT(std::abs(ops[1].density_mode_phase[1].imag()), 0.5);
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
    ASSERT_TRUE(closed);
    const Modes exact = gaussian_derivatives(lat, q, positions, millers);
    Modes projected;
    ModuleDFPT::project_q_drho_modes(exact, ops, projected);
    expect_same(exact, projected);
}

TEST(DFPTQSymmetry, BilinearConjugatesTheColumnCellPhase)
{
    std::vector<ModuleDFPT::ModeOpImage> group(3);
    for (int shift = 0; shift < 3; ++shift)
    {
        group[shift].rot_cart = ModuleBase::Matrix3();
        group[shift].kg = ModuleBase::Matrix3();
        group[shift].gtrans_frac = ModuleBase::Vector3<double>(shift / 3.0, 0, 0);
        group[shift].image_atom = {shift, (shift + 1) % 3, (shift + 2) % 3};
    }
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {1.0 / 3, 0, 0}, {2.0 / 3, 0, 0}};
    const ModuleBase::Vector3<double> q(1.0 / 3, 0, 0);
    const std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, false);
    ASSERT_EQ(ops.size(), 3u);
    ModuleBase::ComplexMatrix matrix(9, 9, true);
    matrix(0, 3) = 1;
    matrix(3, 0) = 1;
    ModuleDFPT::reconstruct_q_matrix(ops, matrix);
    const double angle = ModuleBase::TWO_PI / 3;
    const std::complex<double> wrapped = std::polar(1.0 / 3, angle);
    EXPECT_NEAR(std::abs(matrix(0, 3) - 1.0 / 3), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(3, 6) - 1.0 / 3), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(6, 0) - wrapped), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(0, 6) - std::conj(wrapped)), 0, 1e-12);
}

TEST(DFPTQAntiunitary, DiamondGaussianAndRealLinearProjection)
{
    const ModuleBase::Matrix3 lat(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0);
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond_group(lat);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};
    const std::vector<ModuleBase::Vector3<double>> qpoints = {{0.5, 0, 0}, {0, 0.5, 0.5}, {0.173, 0.117, 0.071}};
    const int expected[3] = {12, 16, 1};
    int point = 0;
    for (const ModuleBase::Vector3<double> &q : qpoints)
    {
        std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, true);
        int unitary = 0;
        int antiunitary = 0;
        for (const ModuleDFPT::QModeOp &op : ops)
        {
            unitary += !op.conjugate;
            antiunitary += op.conjugate;
        }
        EXPECT_EQ(unitary, expected[point]);
        EXPECT_EQ(antiunitary, expected[point]);
        const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
        const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
        ASSERT_TRUE(closed);
        const Modes exact = gaussian_derivatives(lat, q, positions, millers);
        for (const ModuleDFPT::QModeOp &op : ops)
        {
            const std::vector<ModuleDFPT::QModeOp> single = {op};
            Modes transformed;
            ModuleDFPT::project_q_drho_modes(exact, single, transformed);
            expect_same(exact, transformed);
        }
        ModuleBase::ComplexMatrix physical(6, 6, true);
        for (int row = 0; row < 6; ++row)
        {
            for (int column = 0; column < 6; ++column)
            {
                for (size_t ig = 0; ig < millers.size(); ++ig)
                {
                    physical(row, column) += std::conj(exact[row][ig]) * exact[column][ig];
                }
            }
        }
        const ModuleBase::ComplexMatrix reference = physical;
        ModuleDFPT::reconstruct_q_matrix(ops, physical);
        for (int row = 0; row < 6; ++row)
        {
            for (int column = 0; column < 6; ++column)
            {
                const double difference = std::abs(physical(row, column) - reference(row, column));
                EXPECT_LT(difference, 2e-12);
            }
        }
        Modes arbitrary = exact;
        for (size_t mode = 0; mode < arbitrary.size(); ++mode)
        {
            for (size_t ig = 0; ig < millers.size(); ++ig)
            {
                const double real_argument = 0.31 * mode + ig;
                const double imaginary_argument = 0.27 * ig - mode;
                const double real_part = std::sin(real_argument);
                const double imaginary_part = std::cos(imaginary_argument);
                arbitrary[mode][ig] += std::complex<double>(real_part, imaginary_part);
            }
        }
        Modes once;
        Modes twice;
        ModuleDFPT::project_q_drho_modes(arbitrary, ops, once);
        ModuleDFPT::project_q_drho_modes(once, ops, twice);
        expect_same(once, twice);
        ModuleBase::ComplexMatrix matrix(6, 6, true);
        for (int row = 0; row < 6; ++row)
        {
            for (int column = 0; column < 6; ++column)
            {
                const double real_argument = 0.31 * row + 0.17 * column;
                const double imaginary_argument = 0.53 * row - 0.27 * column;
                const double real_part = std::sin(real_argument);
                const double imaginary_part = std::cos(imaginary_argument);
                matrix(row, column) = std::complex<double>(real_part, imaginary_part);
            }
        }
        ModuleDFPT::reconstruct_q_matrix(ops, matrix);
        const ModuleBase::ComplexMatrix projected = matrix;
        ModuleDFPT::reconstruct_q_matrix(ops, matrix);
        double imaginary_max = 0.0;
        for (int row = 0; row < 6; ++row)
        {
            for (int column = 0; column < 6; ++column)
            {
                const double error = std::abs(matrix(row, column) - projected(row, column));
                EXPECT_LT(error, 2e-12);
                const double imaginary = std::abs(matrix(row, column).imag());
                imaginary_max = std::max(imaginary_max, imaginary);
            }
        }
        if (point == 2)
        {
            EXPECT_GT(imaginary_max, 0.01); // A legal antiunitary member does not make generic-q M real.
        }
        ++point;
    }
}

TEST(DFPTQAntiunitary, HalfTranslationAndConjugationKeepTheSamePhysicalOracle)
{
    ModuleDFPT::ModeOpImage identity;
    identity.rot_cart = ModuleBase::Matrix3();
    identity.kg = ModuleBase::Matrix3();
    identity.image_atom = {0, 1};
    ModuleDFPT::ModeOpImage half = identity;
    half.gtrans_frac = ModuleBase::Vector3<double>(0.5, 0, 0);
    half.image_atom = {1, 0};
    const std::vector<ModuleDFPT::ModeOpImage> group = {identity, half};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.5, 0, 0}};
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    const ModuleBase::Matrix3 lat;
    const std::vector<ModuleBase::Vector3<int>> millers = harmonics(lat, q);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q, true);
    ASSERT_EQ(ops.size(), 4u);
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
    ASSERT_TRUE(closed);
    const Modes exact = gaussian_derivatives(lat, q, positions, millers);
    Modes projected;
    ModuleDFPT::project_q_drho_modes(exact, ops, projected);
    expect_same(exact, projected);
    Modes arbitrary = exact;
    arbitrary[0][0] += std::complex<double>(1, 2);
    Modes once;
    Modes twice;
    ModuleDFPT::project_q_drho_modes(arbitrary, ops, once);
    ModuleDFPT::project_q_drho_modes(once, ops, twice);
    expect_same(once, twice);
}

TEST(DFPTQStarRepresentation, DiamondSourceToTargetGaussianGramMatrix)
{
    const ModuleBase::Matrix3 lattice(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0);
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond_group(lattice);
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};
    const std::vector<ModuleBase::Vector3<double>> sources = {{0.173, 0.117, 0.071}, {0.5, 0, 0}};
    for (const ModuleBase::Vector3<double> &source : sources)
    {
        const std::vector<ModuleBase::Vector3<int>> source_millers = harmonics(lattice, source);
        const Modes source_values = gaussian_derivatives(lattice, source, positions, source_millers);
        ModuleBase::ComplexMatrix source_matrix(6, 6, true);
        for (int row = 0; row < 6; ++row)
        {
            for (int column = 0; column < 6; ++column)
            {
                for (size_t ig = 0; ig < source_millers.size(); ++ig)
                {
                    source_matrix(row, column) += std::conj(source_values[row][ig]) * source_values[column][ig];
                }
            }
        }
        for (const ModuleDFPT::ModeOpImage &spatial : group)
        {
            for (int branch = 0; branch < 2; ++branch)
            {
                const bool conjugate = branch == 1;
                const double sign = conjugate ? -1.0 : 1.0;
                const ModuleBase::Vector3<double> rotated = source * spatial.kg;
                ModuleBase::Vector3<double> target = rotated * sign;
                for (int direction = 0; direction < 3; ++direction)
                {
                    target[direction] -= std::floor(target[direction] + 0.5);
                }
                ModuleDFPT::QModeOp operation;
                const bool valid =
                    ModuleDFPT::build_q_mode_image(spatial, positions, source, target, conjugate, operation);
                ASSERT_TRUE(valid);
                const std::vector<ModuleBase::Vector3<int>> target_millers = harmonics(lattice, target);
                const Modes target_values = gaussian_derivatives(lattice, target, positions, target_millers);
                ModuleBase::ComplexMatrix transformed = source_matrix;
                const std::vector<ModuleDFPT::QModeOp> single = {operation};
                ModuleDFPT::reconstruct_q_matrix(single, transformed);
                for (int row = 0; row < 6; ++row)
                {
                    for (int column = 0; column < 6; ++column)
                    {
                        std::complex<double> exact;
                        for (size_t ig = 0; ig < target_millers.size(); ++ig)
                        {
                            exact += std::conj(target_values[row][ig]) * target_values[column][ig];
                        }
                        const double error = std::abs(transformed(row, column) - exact);
                        EXPECT_LT(error, 2e-12);
                    }
                }
            }
        }
    }
}
