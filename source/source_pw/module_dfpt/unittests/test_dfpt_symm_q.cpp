#include "dfpt_test_tool.h"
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
    const dfpt_test::Diamond diamond;
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond.mode_images();
    ASSERT_EQ(group.size(), 48u);
    const std::vector<ModuleBase::Vector3<double>> qpoints = {{0.5, 0, 0}, {0, 0.5, 0.5}, {0.173, 0.277, 0.311}};
    for (const ModuleBase::Vector3<double> &q : qpoints)
    {
        std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, diamond.positions, q);
        const std::vector<ModuleBase::Vector3<int>> millers = harmonics(diamond.lattice, q);
        ASSERT_FALSE(ops.empty());
        const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, millers);
        ASSERT_TRUE(closed);
        const Modes exact = gaussian_derivatives(diamond.lattice, q, diamond.positions, millers);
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
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q);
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
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q);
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
    const dfpt_test::Diamond diamond;
    const std::vector<ModuleDFPT::ModeOpImage> group = diamond.mode_images();
    ASSERT_EQ(group.size(), 48u);
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, diamond.positions, q);
    ASSERT_EQ(ops.size(), 12u);
    const std::vector<ModuleBase::Vector3<int>> incomplete = {{0, 0, 0}};
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, incomplete);
    EXPECT_FALSE(closed);
    std::vector<ModuleDFPT::ModeOpImage> invalid(1, group[0]);
    invalid[0].image_atom = {0, 0};
    const ModuleBase::Vector3<double> gamma;
    const std::vector<ModuleDFPT::QModeOp> bad = ModuleDFPT::build_q_mode_images(invalid, diamond.positions, gamma);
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
    std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q);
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
    const std::vector<ModuleDFPT::QModeOp> ops = ModuleDFPT::build_q_mode_images(group, positions, q);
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
