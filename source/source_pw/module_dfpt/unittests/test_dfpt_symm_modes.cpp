#include "dfpt_test_tool.h"
#include "source_base/complexmatrix.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <vector>

namespace
{

bool is_cell_shift(const ModuleBase::Vector3<double> &shift)
{
    const double tolerance = 1.0e-12;
    const double dx = shift.x - std::round(shift.x);
    const double dy = shift.y - std::round(shift.y);
    const double dz = shift.z - std::round(shift.z);
    const bool cell_x = std::abs(dx) < tolerance;
    const bool cell_y = std::abs(dy) < tolerance;
    const bool cell_z = std::abs(dz) < tolerance;
    return cell_x && cell_y && cell_z;
}

} // namespace

std::vector<ModuleDFPT::ModeOpImage> dfpt_test::Diamond::mode_images() const
{
    const std::vector<ModuleBase::Matrix3> rotations = fcc_gmatrices();
    const int nops = static_cast<int>(rotations.size());
    const int nat = static_cast<int>(positions.size());
    const ModuleBase::Vector3<double> &tau = positions[1];
    const std::vector<int> fixed_sites{0, 1};
    std::vector<std::vector<int>> atom_images(nops, fixed_sites);
    std::vector<ModuleBase::Vector3<double>> translations(nops);
    int swap_count = 0;
    for (int iop = 0; iop < nops; ++iop)
    {
        // In diamond, tau S is either tau or -tau modulo the FCC lattice.
        const ModuleBase::Vector3<double> rotated_tau = tau * rotations[iop];
        const ModuleBase::Vector3<double> site_shift = rotated_tau - tau;
        if (!is_cell_shift(site_shift))
        {
            const ModuleBase::Vector3<double> swap_shift = rotated_tau + tau;
            const bool swaps_sites = is_cell_shift(swap_shift);
            EXPECT_TRUE(swaps_sites);
            translations[iop] = tau;
            atom_images[iop] = {1, 0};
            ++swap_count;
        }
    }
    EXPECT_EQ(swap_count, 24);
    const ModuleBase::Matrix3 *direct_ops = rotations.data();
    const ModuleBase::Vector3<double> *shifts = translations.data();
    return ModuleDFPT::build_mode_images(lattice, direct_ops, shifts, atom_images, nops, nat);
}

TEST(DFPTModeImages, FccGaussianDisplacementsAreFixedByTheSpaceGroup)
{
    // Independent oracle: translate a spherical Gaussian at each diamond
    // site and differentiate its Fourier coefficients with respect to a
    // CARTESIAN atomic displacement. This exercises the production row
    // convention x' = x*S+t on a nonorthogonal lattice, all atom swaps,
    // fractional translations and non-self-inverse rotations together.
    const dfpt_test::Diamond diamond;
    const ModuleBase::Matrix3 reciprocal = diamond.lattice.Inverse().Transpose();
    const ModuleBase::Vector3<double> &tau = diamond.positions[1];
    const int nat = static_cast<int>(diamond.positions.size());
    const std::vector<ModuleDFPT::ModeOpImage> ops = diamond.mode_images();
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

TEST(DFPTGammaMatrix, TimeReversalOnlyPreservesOrbitAndSelfPointWeights)
{
    // Gamma is self-paired. The representative k carries both k and -k.
    const double gamma[3] = {1, -2, 3};
    const std::complex<double> k[3] = {{1, 2}, {-3, 1}, {2, -1}};
    ModuleBase::ComplexMatrix reduced(3, 3, true);
    ModuleBase::ComplexMatrix full(3, 3, true);
    for (int row = 0; row < 3; ++row)
    {
        for (int col = 0; col < 3; ++col)
        {
            const double self = gamma[row] * gamma[col];
            const std::complex<double> k_term = k[row] * std::conj(k[col]);
            reduced(row, col) = (self + 2.0 * k_term) / 3.0;
            full(row, col) = (self + k_term + std::conj(k_term)) / 3.0;
        }
    }
    ASSERT_NE(reduced(0, 1).imag(), 0.0);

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
