#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <vector>

namespace
{
using MillerIndex = ModuleBase::Vector3<int>;
using RhoG = std::vector<std::complex<double>>;
using ModeDensities = std::vector<RhoG>;

constexpr int fft_side = 7;
constexpr int fft_volume = fft_side * fft_side * fft_side;

int signed_miller(int slot) { return slot > fft_side / 2 ? slot - fft_side : slot; }

// The sphere |G|^2 <= 4 in cubic reciprocal units has 33 plane waves.
// Traverse the FFT box in storage order so that z varies fastest.
struct RhoGrid
{
    std::vector<int> fft_to_pw;
    std::vector<MillerIndex> millers;

    RhoGrid()
    {
        const int absent_pw = -1;
        const int max_miller2 = 4;
        fft_to_pw.assign(fft_volume, absent_pw);
        for (int slot = 0; slot < fft_volume; ++slot)
        {
            const int ix = slot / (fft_side * fft_side);
            const int iy = slot / fft_side % fft_side;
            const int iz = slot % fft_side;
            const int gx = signed_miller(ix);
            const int gy = signed_miller(iy);
            const int gz = signed_miller(iz);
            const MillerIndex miller(gx, gy, gz);
            if (miller.norm2() <= max_miller2)
            {
                fft_to_pw[slot] = static_cast<int>(millers.size());
                millers.push_back(miller);
            }
        }
    }

    int pw_index(const MillerIndex &miller) const
    {
        const int ix = (miller.x + fft_side) % fft_side;
        const int iy = (miller.y + fft_side) % fft_side;
        const int iz = (miller.z + fft_side) % fft_side;
        return fft_to_pw[(ix * fft_side + iy) * fft_side + iz];
    }

    ModeDensities project_modes(const ModeDensities &drho_g, const std::vector<ModuleDFPT::ModeOpImage> &ops)
    {
        ModeDensities sym_drho_g;
        int *grid_map = fft_to_pw.data();
        ModuleDFPT::project_drho_modes(
            drho_g, ops, sym_drho_g, grid_map, fft_side, fft_side, fft_side, fft_side, fft_side, fft_side);
        return sym_drho_g;
    }
};

RhoG rotate_rho(
    const RhoG &rho_g,
    std::vector<int> &fft_to_pw,
    const ModuleBase::Matrix3 &kg,
    const ModuleBase::Vector3<double> &translation)
{
    const int npw = static_cast<int>(rho_g.size());
    RhoG rotated_rho(npw);
    const std::complex<double> *rho_coeff = rho_g.data();
    std::complex<double> *rot_coeff = rotated_rho.data();
    int *grid_map = fft_to_pw.data();
    ModuleSymmetry::Symmetry::rhog_rotate_one(
        rho_coeff, rot_coeff, npw, grid_map, fft_side, fft_side, fft_side, fft_side, fft_side, fft_side, kg,
        translation);
    return rotated_rho;
}

std::complex<double> gaussian_g(const MillerIndex &miller, const ModuleBase::Vector3<double> &center)
{
    const double sigma_frac2 = 0.02;
    const double exponent = -sigma_frac2 * miller.norm2();
    const double radial = std::exp(exponent);
    const ModuleBase::Vector3<double> g_frac(miller);
    const double phase = -ModuleBase::TWO_PI * (g_frac * center);
    return std::polar(radial, phase);
}
} // namespace

TEST(DFPTRhogRotate, GaussianDensityMapsToTheRotatedCenter)
{
    RhoGrid grid;
    const size_t npw = grid.millers.size();
    ASSERT_EQ(npw, 33u);
    const ModuleBase::Vector3<double> centers[] = {{0.13, 0.21, 0.34}, {0.05, 0.27, 0.11}, {0.22, 0.08, 0.41}};
    struct SpatialOp
    {
        ModuleBase::Matrix3 rotation;
        ModuleBase::Vector3<double> translation;
    };
    // C4z, reflection in xy, inversion and a twofold rotation with a fractional translation.
    const SpatialOp probes[] = {{{0, -1, 0, 1, 0, 0, 0, 0, 1}, {}}, {{1, 0, 0, 0, 1, 0, 0, 0, -1}, {}},
        {{-1, 0, 0, 0, -1, 0, 0, 0, -1}, {}}, {{0, 1, 0, 1, 0, 0, 0, 0, -1}, {0.25, 0.0, 0.125}}};
    for (const ModuleBase::Vector3<double> &center : centers)
    {
        RhoG rho_g(npw);
        for (size_t ig = 0; ig < npw; ++ig)
        {
            rho_g[ig] = gaussian_g(grid.millers[ig], center);
        }
        for (const SpatialOp &op : probes)
        {
            // Rotate the fractional center as a column and Miller indices as rows.
            const ModuleBase::Vector3<double> image_center = op.rotation * center + op.translation;
            const ModuleBase::Matrix3 kg = op.rotation.Transpose();
            const RhoG rotated_rho = rotate_rho(rho_g, grid.fft_to_pw, kg, op.translation);
            for (size_t ig = 0; ig < npw; ++ig)
            {
                const std::complex<double> expected = gaussian_g(grid.millers[ig], image_center);
                const double amplitude = std::abs(expected);
                const double scale = std::max(1.0, amplitude);
                const double tolerance = 1.0e-9 * scale;
                EXPECT_NEAR(rotated_rho[ig].real(), expected.real(), tolerance);
                EXPECT_NEAR(rotated_rho[ig].imag(), expected.imag(), tolerance);
            }
        }
    }
}

namespace
{
// On a unit cubic lattice, the direct fractional row action is the
// transpose of the Cartesian column rotation. Include the identity once.
std::vector<ModuleDFPT::ModeOpImage> mode_pair(const ModuleBase::Matrix3 &rotation, const std::vector<int> &atom_map)
{
    const int nops = 2;
    const int nat = static_cast<int>(atom_map.size());
    const ModuleBase::Matrix3 cubic;
    const ModuleBase::Matrix3 direct_rot = rotation.Transpose();
    const ModuleBase::Matrix3 rotations[nops] = {{}, direct_rot};
    const ModuleBase::Vector3<double> translations[nops];
    std::vector<int> fixed_sites(nat);
    const int first_atom = 0;
    std::iota(fixed_sites.begin(), fixed_sites.end(), first_atom);
    const std::vector<std::vector<int>> atom_images = {fixed_sites, atom_map};
    return ModuleDFPT::build_mode_images(cubic, rotations, translations, atom_images, nops, nat);
}

void expect_modes(const ModeDensities &projected, const ModeDensities &expected)
{
    ASSERT_EQ(projected.size(), expected.size());
    for (size_t mode = 0; mode < expected.size(); ++mode)
    {
        ASSERT_EQ(projected[mode].size(), expected[mode].size());
        for (size_t ig = 0; ig < expected[mode].size(); ++ig)
        {
            EXPECT_NEAR(projected[mode][ig].real(), expected[mode][ig].real(), 1.0e-9);
            EXPECT_NEAR(projected[mode][ig].imag(), expected[mode][ig].imag(), 1.0e-9);
        }
    }
}
} // namespace

TEST(DFPTModeProjection, IdentityOperationReproducesTheInput)
{
    RhoGrid grid;
    const size_t npw = grid.millers.size();
    const int nmodes = 6; // Two sites, three displacements each.
    ModeDensities drho_g(nmodes);
    for (int mode = 0; mode < nmodes; ++mode)
    {
        const std::complex<double> mode_offset{0.1 * mode + 0.3, 0.05 * mode - 0.1};
        for (size_t ig = 0; ig < npw; ++ig)
        {
            const std::complex<double> g_offset{0.01 * ig, -0.02 * ig};
            const std::complex<double> coefficient = mode_offset + g_offset;
            drho_g[mode].push_back(coefficient);
        }
    }
    ModuleDFPT::ModeOpImage identity;
    identity.image_atom = {0, 1};
    const ModeDensities projected = grid.project_modes(drho_g, {identity});
    ASSERT_EQ(projected.size(), nmodes);
    for (int mode = 0; mode < nmodes; ++mode)
    {
        ASSERT_EQ(projected[mode].size(), npw);
        for (size_t ig = 0; ig < npw; ++ig)
        {
            EXPECT_DOUBLE_EQ(projected[mode][ig].real(), drho_g[mode][ig].real());
            EXPECT_DOUBLE_EQ(projected[mode][ig].imag(), drho_g[mode][ig].imag());
        }
    }
}

TEST(DFPTModeProjection, GroupCovariantVectorIsAFixedPoint)
{
    RhoGrid grid;
    const size_t npw = grid.millers.size();
    const RhoG zero_g(npw);
    const int nmodes = 3;
    const int in_plane = 2;
    ModeDensities drho_g(nmodes, zero_g);
    // C4z maps sign(Gx) to sign(Gy) and sign(Gy) to -sign(Gx).
    // Specify both components independently of the density rotation routine.
    for (size_t ig = 0; ig < npw; ++ig)
    {
        const MillerIndex &miller = grid.millers[ig];
        const MillerIndex opposite = -miller;
        const int ig_minus = grid.pw_index(opposite);
        ASSERT_GE(ig_minus, 0);
        const int miller2 = miller.norm2();
        const double exponent = -0.1 * std::sqrt(miller2);
        const std::complex<double> radial = std::complex<double>(0.3, 0.1) * std::exp(exponent);
        for (int axis = 0; axis < in_plane; ++axis)
        {
            if (miller[axis] != 0)
            {
                drho_g[axis][ig] = miller[axis] > 0 ? radial : -radial;
            }
        }
    }
    const ModuleBase::Matrix3 c4z(0, -1, 0, 1, 0, 0, 0, 0, 1);
    const std::vector<ModuleDFPT::ModeOpImage> ops = mode_pair(c4z, {0});
    ASSERT_EQ(ops.size(), 2u);
    const ModeDensities projected = grid.project_modes(drho_g, ops);
    expect_modes(projected, drho_g);
}

TEST(DFPTModeProjection, ProjectionIsIdempotent)
{
    RhoGrid grid;
    const size_t npw = grid.millers.size();
    const int nmodes = 6; // Two sites, three displacements each.
    ModeDensities drho_g(nmodes);
    for (int mode = 0; mode < nmodes; ++mode)
    {
        for (size_t ig = 0; ig < npw; ++ig)
        {
            const double real_phase = 0.7 * mode + 0.11 * ig;
            const double imag_phase = 0.5 * mode + 0.23 * ig;
            const double real_part = 0.3 * std::sin(real_phase);
            const double imag_part = 0.2 * std::cos(imag_phase);
            drho_g[mode].emplace_back(real_part, imag_part);
        }
    }
    const ModuleBase::Matrix3 c2z(-1, 0, 0, 0, -1, 0, 0, 0, 1);
    const std::vector<ModuleDFPT::ModeOpImage> ops = mode_pair(c2z, {1, 0});
    ASSERT_EQ(ops.size(), 2u);
    const ModeDensities projected = grid.project_modes(drho_g, ops);
    ASSERT_EQ(projected.size(), nmodes);
    for (const RhoG &mode_rho : projected)
    {
        ASSERT_EQ(mode_rho.size(), npw);
    }
    const ModeDensities reprojected = grid.project_modes(projected, ops);
    expect_modes(reprojected, projected);

    // At G = 0 the twofold rotation swaps sites and reverses x. An
    // average that ignores the site exchange can still be idempotent.
    const MillerIndex origin;
    const int ig0 = grid.pw_index(origin);
    ASSERT_GE(ig0, 0);
    const int first_x = 0;
    const int second_x = 3;
    const std::complex<double> expected = 0.5 * (drho_g[first_x][ig0] - drho_g[second_x][ig0]);
    EXPECT_NEAR(projected[first_x][ig0].real(), expected.real(), 1.0e-9);
    EXPECT_NEAR(projected[first_x][ig0].imag(), expected.imag(), 1.0e-9);
}

TEST(DFPTRhogRotate, NegativeEdgeHarmonicUsesItsSignedMillerIndex)
{
    // The full box includes Gx = -3, outside the sparse sphere above.
    std::vector<int> fft_to_pw(fft_volume);
    const int first_pw = 0;
    std::iota(fft_to_pw.begin(), fft_to_pw.end(), first_pw);
    RhoG rho_g(fft_volume);
    const int edge_g = fft_side / 2;
    const int source_slot = (fft_side - edge_g) * fft_side * fft_side;
    const int image_slot = edge_g * fft_side * fft_side;
    rho_g[source_slot] = {0.3, -0.7};
    const ModuleBase::Matrix3 inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    const ModuleBase::Vector3<double> translation(0.25, 0.0, 0.0);
    const RhoG rotated_rho = rotate_rho(rho_g, fft_to_pw, inversion, translation);
    const double phase = -ModuleBase::TWO_PI * edge_g * translation.x;
    const std::complex<double> expected = rho_g[source_slot] * std::polar(1.0, phase);
    const std::complex<double> difference = rotated_rho[image_slot] - expected;
    const double error = std::abs(difference);
    EXPECT_NEAR(error, 0.0, 1.0e-12);
}
