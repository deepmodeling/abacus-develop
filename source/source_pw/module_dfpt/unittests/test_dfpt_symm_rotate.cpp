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

TEST(DFPTModeProjection, IdentityOperationReproducesTheInput)
{
    // the identity op (identity gmatrix, zero gtrans, identity atom map)
    // projects every mode to itself: the joint projection degenerates to
    // the plain copy
    RhoGrid grid;
    const int npw = static_cast<int>(grid.millers.size());
    const int nmodes = 6;
    std::vector<std::vector<std::complex<double>>> modes_in(nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        const std::complex<double> mode_offset{0.1 * m + 0.3, 0.05 * m - 0.1};
        modes_in[m].assign(npw, mode_offset);
        for (int ig = 0; ig < npw; ++ig)
        {
            modes_in[m][ig] += std::complex<double>(0.01 * ig, -0.02 * ig);
        }
    }
    ModuleDFPT::ModeOpImage identity;
    identity.rot_cart = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    identity.kg = identity.rot_cart.Transpose();
    identity.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    identity.image_atom = {0, 1};
    const ModeDensities modes_out = grid.project_modes(modes_in, {identity});
    ASSERT_EQ(modes_out.size(), nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            EXPECT_DOUBLE_EQ(modes_out[m][ig].real(), modes_in[m][ig].real());
            EXPECT_DOUBLE_EQ(modes_out[m][ig].imag(), modes_in[m][ig].imag());
        }
    }
}

TEST(DFPTModeProjection, GroupCovariantVectorIsAFixedPoint)
{
    // the covariance condition f_{g(i)} = g . f_i links the mode orbit to
    // the density rotation. Construct fx as a strictly C2z-odd G-space
    // array (coefficient antisymmetric under G -> -G), fy as its C4z
    // image through the same rhog_rotate_one machinery; the joint
    // projection then has the pair as a fixed point: F_x = (fx + (-1)
    // C4z fy)/2 = (fx + (-1) C2z fx)/2 = (fx + fx)/2.
    RhoGrid grid;
    const int npw = static_cast<int>(grid.millers.size());
    RhoG fx(npw);
    for (int ig = 0; ig < npw; ++ig)
    {
        const MillerIndex &miller = grid.millers[ig];
        if (miller.x <= 0)
        {
            continue;
        }
        const MillerIndex opposite = -miller;
        const int ig_minus = grid.pw_index(opposite);
        ASSERT_GE(ig_minus, 0);
        const int miller2 = miller.norm2();
        const double radius = std::sqrt(miller2);
        const double exponent = -0.1 * radius;
        fx[ig] = std::complex<double>(0.3, 0.1) * std::exp(exponent);
        fx[ig_minus] = -fx[ig];
    }
    const ModuleBase::Matrix3 c4_rot(0, -1, 0, 1, 0, 0, 0, 0, 1);
    const ModuleBase::Matrix3 kg = c4_rot.Transpose();
    const ModuleBase::Vector3<double> translation;
    const RhoG fy = rotate_rho(fx, grid.fft_to_pw, kg, translation);
    // the z mode: R e_z = e_z under C4z, so the covariant partner is the
    // projection of fx onto the z-invariant subspace; the C2z-odd base
    // has zero z component, so fz = 0 completes the 3N basis
    const RhoG fz(npw);
    std::vector<std::vector<std::complex<double>>> modes_in = {fx, fy, fz};
    ModuleDFPT::ModeOpImage eye;
    eye.rot_cart = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    eye.kg = eye.rot_cart;
    eye.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    eye.image_atom = {0};
    ModuleDFPT::ModeOpImage c4z;
    c4z.rot_cart = c4_rot;
    c4z.kg = c4z.rot_cart.Transpose();
    c4z.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    c4z.image_atom = {0};
    const ModeDensities modes_out = grid.project_modes(modes_in, {eye, c4z});
    for (int m = 0; m < 2; ++m)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            EXPECT_NEAR(modes_out[m][ig].real(), modes_in[m][ig].real(), 1.0e-9);
            EXPECT_NEAR(modes_out[m][ig].imag(), modes_in[m][ig].imag(), 1.0e-9);
        }
    }
}

TEST(DFPTModeProjection, ProjectionIsIdempotent)
{
    // the group projection is idempotent: P(P(A)) = P(A) for any input.
    // A violation means the operator is not a projection (a wrong mode
    // table or weight structure), which would make the outer fixed-point
    // iteration diverge regardless of the mixing -- the diagnostic for
    // the 83% |P(A)-A| with non-decaying residuals.
    RhoGrid grid;
    const int npw = static_cast<int>(grid.millers.size());
    const int nmodes = 6; // two atoms, full 3N basis
    // random-ish input
    std::vector<std::vector<std::complex<double>>> modes_in(nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        modes_in[m].resize(npw);
        for (int ig = 0; ig < npw; ++ig)
        {
            modes_in[m][ig] =
                std::complex<double>(0.3 * std::sin(0.7 * m + 0.11 * ig), 0.2 * std::cos(0.5 * m + 0.23 * ig));
        }
    }
    // the cubic group: identity + C4z + C2z + C4z^3 + 2 face rotations,
    // atom swap under the two-fold (diamond-like 2-atom table)
    std::vector<ModuleDFPT::ModeOpImage> ops;
    ModuleDFPT::ModeOpImage eye;
    eye.rot_cart = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    eye.kg = eye.rot_cart;
    eye.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    eye.image_atom = {0, 1};
    ops.push_back(eye);
    ModuleDFPT::ModeOpImage c2swap;
    c2swap.rot_cart = ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, 1);
    c2swap.kg = c2swap.rot_cart.Transpose();
    c2swap.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    c2swap.image_atom = {1, 0};
    ops.push_back(c2swap);
    const ModeDensities projected = grid.project_modes(modes_in, ops);
    const ModeDensities reprojected = grid.project_modes(projected, ops);
    for (int m = 0; m < nmodes; ++m)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            EXPECT_NEAR(reprojected[m][ig].real(), projected[m][ig].real(), 1.0e-9);
            EXPECT_NEAR(reprojected[m][ig].imag(), projected[m][ig].imag(), 1.0e-9);
        }
    }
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
