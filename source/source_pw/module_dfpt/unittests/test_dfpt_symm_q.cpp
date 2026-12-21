#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm_q.h"

#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <vector>

namespace
{
using Modes = std::vector<std::vector<std::complex<double>>>;
using MillerIndex = ModuleBase::Vector3<int>;
using Fractional = ModuleBase::Vector3<double>;
using ModeImages = std::vector<ModuleDFPT::ModeOpImage>;
using QModeImages = std::vector<ModuleDFPT::QModeOp>;
constexpr double third = 1.0 / 3.0;

std::vector<MillerIndex> harmonics(const ModuleBase::Matrix3 &reciprocal, const Fractional &q_frac)
{
    // Enumerate the closed G+q sphere independently of the production map.
    const int g_limit = 6;
    const double cutoff2 = 12.0 + 1e-10;
    std::vector<MillerIndex> millers;
    for (int x = -g_limit; x <= g_limit; ++x)
    {
        for (int y = -g_limit; y <= g_limit; ++y)
        {
            for (int z = -g_limit; z <= g_limit; ++z)
            {
                const Fractional g_frac(x, y, z);
                const ModuleBase::Vector3<double> wave = (g_frac + q_frac) * reciprocal;
                if (wave.norm2() < cutoff2)
                {
                    millers.emplace_back(x, y, z);
                }
            }
        }
    }
    return millers;
}

// Both sublattices are fixed modulo lattice translations. The q-dependent
// phase of a translated site is determined from its fractional position.
ModeImages hex_modes(
    const ModuleBase::Matrix3 &lattice, ModuleBase::Matrix3 generator, const std::vector<int> &fixed_sites)
{
    const int ngen = 1;
    const int nat = static_cast<int>(fixed_sites.size());
    ModuleSymmetry::Symmetry hex;
    hex.matrigen(&generator, ngen, hex.gmatrix, hex.nrotk);
    const std::vector<std::vector<int>> atom_images(hex.nrotk, fixed_sites);
    return ModuleDFPT::build_mode_images(lattice, hex.gmatrix, hex.gtrans, atom_images, hex.nrotk, nat);
}

void expect_modes(const Modes &reference, const Modes &projected)
{
    ASSERT_EQ(projected.size(), reference.size());
    for (size_t mode = 0; mode < reference.size(); ++mode)
    {
        ASSERT_EQ(projected[mode].size(), reference[mode].size());
        for (size_t ig = 0; ig < reference[mode].size(); ++ig)
        {
            const std::complex<double> diff = projected[mode][ig] - reference[mode][ig];
            const double error = std::abs(diff);
            ASSERT_LT(error, 2e-12) << "mode " << mode << ", harmonic " << ig;
        }
    }
}

// The analytic Gaussian displacement response is a fixed point of the
// finite-q projector. Return it for tests that perturb the fixed point.
void check_gaussian(
    const ModuleBase::Matrix3 &lattice,
    const Fractional &q_frac,
    const std::vector<Fractional> &positions,
    QModeImages &ops,
    Modes &drho_gq)
{
    const ModuleBase::Matrix3 reciprocal = lattice.Inverse().Transpose();
    const std::vector<MillerIndex> millers = harmonics(reciprocal, q_frac);
    ASSERT_FALSE(millers.empty());
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q_frac, millers);
    ASSERT_TRUE(closed);
    const size_t nmodes = 3 * positions.size();
    const std::vector<std::complex<double>> zero_g(millers.size());
    drho_gq.assign(nmodes, zero_g);
    for (size_t ig = 0; ig < millers.size(); ++ig)
    {
        const Fractional g_frac(millers[ig]);
        const Fractional wave_frac = g_frac + q_frac;
        const ModuleBase::Vector3<double> wave_cart = wave_frac * reciprocal;
        const double exponent = -0.2 * wave_cart.norm2();
        const double radial = std::exp(exponent);
        for (size_t atom = 0; atom < positions.size(); ++atom)
        {
            const double phase = -ModuleBase::TWO_PI * (wave_frac * positions[atom]);
            const std::complex<double> gaussian = std::polar(radial, phase);
            for (int axis = 0; axis < 3; ++axis)
            {
                drho_gq[3 * atom + axis][ig] = std::complex<double>(0, -wave_cart[axis]) * gaussian;
            }
        }
    }
    Modes projected;
    ModuleDFPT::project_q_drho_modes(drho_gq, ops, projected);
    expect_modes(drho_gq, projected);
}
} // namespace

TEST(DFPTQSymmetry, DiamondBoundaryGaussianOracleAndIdempotence)
{
    const dfpt_test::Diamond diamond;
    const ModeImages group = diamond.mode_images();
    ASSERT_EQ(group.size(), 48u);
    const Fractional generic_q(0.173, 0.277, 0.311);
    const std::vector<Fractional> qpoints = {{0.5, 0, 0}, {0, 0.5, 0.5}, generic_q};
    for (const ModuleBase::Vector3<double> &q : qpoints)
    {
        QModeImages ops = ModuleDFPT::build_q_mode_images(group, diamond.positions, q);
        ASSERT_FALSE(ops.empty());
        Modes trial_drho;
        ASSERT_NO_FATAL_FAILURE(check_gaussian(diamond.lattice, q, diamond.positions, ops, trial_drho));
        for (size_t mode = 0; mode < trial_drho.size(); ++mode)
        {
            for (size_t ig = 0; ig < trial_drho[mode].size(); ++ig)
            {
                const double real_phase = 0.31 * mode + ig;
                const double imag_phase = 0.27 * ig - mode;
                const double real_part = std::sin(real_phase);
                const double imag_part = std::cos(imag_phase);
                trial_drho[mode][ig] += std::complex<double>(real_part, imag_part);
            }
        }
        Modes once;
        Modes twice;
        ModuleDFPT::project_q_drho_modes(trial_drho, ops, once);
        ModuleDFPT::project_q_drho_modes(once, ops, twice);
        expect_modes(once, twice);
        if (q == generic_q)
        {
            EXPECT_EQ(ops.size(), 1u); // inversion*TR is not a UNITARY member
            expect_modes(trial_drho, once);
        }
    }
}

TEST(DFPTQSymmetry, HalfTranslationCombinesCarrierAndAtomCellPhases)
{
    ModuleDFPT::ModeOpImage identity;
    identity.image_atom = {0, 1};
    ModuleDFPT::ModeOpImage half = identity;
    half.gtrans_frac = ModuleBase::Vector3<double>(0.5, 0, 0);
    half.image_atom = {1, 0};
    const ModeImages group = {identity, half};
    const std::vector<Fractional> positions = {{0, 0, 0}, {0.5, 0, 0}};
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    const ModuleBase::Matrix3 lat;
    QModeImages ops = ModuleDFPT::build_q_mode_images(group, positions, q);
    ASSERT_EQ(ops.size(), 2u);
    ASSERT_EQ(ops[1].density_mode_phase.size(), 2u);
    const std::complex<double> phase_error = ops[1].density_mode_phase[1] + 1.0;
    EXPECT_NEAR(std::abs(phase_error), 0, 1e-12);
    Modes trial_drho;
    ASSERT_NO_FATAL_FAILURE(check_gaussian(lat, q, positions, ops, trial_drho));
    trial_drho[0][0] += std::complex<double>(1, 2);
    Modes once;
    Modes twice;
    ModuleDFPT::project_q_drho_modes(trial_drho, ops, once);
    ModuleDFPT::project_q_drho_modes(once, ops, twice);
    expect_modes(once, twice);
}

TEST(DFPTQSymmetry, HexagonalKUsesMillerRatherThanCartesianRotations)
{
    const double c_over_a = 1.3;
    const ModuleBase::Matrix3 lat = dfpt_test::hex_lattice(c_over_a);
    const ModuleBase::Matrix3 sixfold = dfpt_test::hex_c6();
    const std::vector<int> fixed_sites{0};
    const ModeImages group = hex_modes(lat, sixfold, fixed_sites);
    ASSERT_EQ(group.size(), 6u);
    const std::vector<Fractional> positions = {{0, 0, 0}};
    const Fractional q(third, third, 0);
    QModeImages ops = ModuleDFPT::build_q_mode_images(group, positions, q);
    ASSERT_EQ(ops.size(), 3u);
    Modes drho_gq;
    check_gaussian(lat, q, positions, ops, drho_gq);
}

TEST(DFPTQSymmetry, BilinearKeepsComplexCrossBlocksAndBothAtomPhases)
{
    ModuleDFPT::QModeOp identity;
    identity.spatial.image_atom = {0, 1};
    identity.density_mode_phase = {1.0, 1.0};
    ModuleDFPT::QModeOp half = identity;
    half.spatial.image_atom = {1, 0};
    half.density_mode_phase = {1.0, -1.0};
    const QModeImages ops = {identity, half};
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
    const ModeImages group = diamond.mode_images();
    ASSERT_EQ(group.size(), 48u);
    const ModuleBase::Vector3<double> q(0.5, 0, 0);
    QModeImages ops = ModuleDFPT::build_q_mode_images(group, diamond.positions, q);
    ASSERT_EQ(ops.size(), 12u);
    const std::vector<MillerIndex> incomplete = {{0, 0, 0}};
    const bool closed = ModuleDFPT::build_q_harmonic_maps(ops, q, incomplete);
    EXPECT_FALSE(closed);
    ModeImages invalid(1, group[0]);
    invalid[0].image_atom = {0, 0};
    const ModuleBase::Vector3<double> gamma;
    const QModeImages bad = ModuleDFPT::build_q_mode_images(invalid, diamond.positions, gamma);
    EXPECT_TRUE(bad.empty());
}

TEST(DFPTQSymmetry, HoneycombKIncludesComplexCellPhasesOnTheSecondAtom)
{
    const double c_over_a = 1.3;
    const ModuleBase::Matrix3 lat = dfpt_test::hex_lattice(c_over_a);
    const ModuleBase::Matrix3 sixfold = dfpt_test::hex_c6();
    const ModuleBase::Matrix3 threefold = sixfold * sixfold;
    const std::vector<int> fixed_sites{0, 1};
    const ModeImages group = hex_modes(lat, threefold, fixed_sites);
    ASSERT_EQ(group.size(), 3u);
    const std::vector<Fractional> positions = {{0, 0, 0}, {third, 2 * third, 0}};
    const Fractional q(third, third, 0);
    QModeImages ops = ModuleDFPT::build_q_mode_images(group, positions, q);
    ASSERT_EQ(ops.size(), 3u);
    ASSERT_EQ(ops[1].density_mode_phase.size(), 2u);
    const double imag_phase = ops[1].density_mode_phase[1].imag();
    EXPECT_GT(std::abs(imag_phase), 0.5);
    Modes drho_gq;
    check_gaussian(lat, q, positions, ops, drho_gq);
}

TEST(DFPTQSymmetry, BilinearConjugatesTheColumnCellPhase)
{
    ModeImages group(3);
    for (int shift = 0; shift < 3; ++shift)
    {
        const double shift_x = shift * third;
        group[shift].gtrans_frac = Fractional(shift_x, 0, 0);
        group[shift].image_atom = {shift, (shift + 1) % 3, (shift + 2) % 3};
    }
    const std::vector<Fractional> positions = {{0, 0, 0}, {third, 0, 0}, {2 * third, 0, 0}};
    const Fractional q(third, 0, 0);
    const QModeImages ops = ModuleDFPT::build_q_mode_images(group, positions, q);
    ASSERT_EQ(ops.size(), 3u);
    ModuleBase::ComplexMatrix matrix(9, 9, true);
    matrix(0, 3) = 1;
    matrix(3, 0) = 1;
    ModuleDFPT::reconstruct_q_matrix(ops, matrix);
    const double angle = ModuleBase::TWO_PI / 3;
    const std::complex<double> wrapped = std::polar(third, angle);
    EXPECT_NEAR(std::abs(matrix(0, 3) - third), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(3, 6) - third), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(6, 0) - wrapped), 0, 1e-12);
    EXPECT_NEAR(std::abs(matrix(0, 6) - std::conj(wrapped)), 0, 1e-12);
}
