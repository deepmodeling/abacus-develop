// G-space density rotation and mode-projection tests, split from
// test_dfpt_symm.cpp to keep every file under 500 lines. These suites
// share the serial RhoGrid fixture; they exercise rhog_rotate_one
// (module_symmetry/symm_rho_rotate.cpp) and project_drho_modes
// (module_dfpt/dfpt_symm.cpp).
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "source_base/constants.h"
#include "source_base/matrix3.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <vector>

namespace
{

/// a minimal serial rho basis on the cubic test cell (the kq_basis test
/// pattern, trimmed to what rhog_rotate_one needs: the G-list, the
/// stick/FFT maps and the grid dims)
struct RhoGrid
{
    RhoGrid() = default;
    RhoGrid(const RhoGrid &) = delete;
    RhoGrid &operator=(const RhoGrid &) = delete;

    ModulePW::PW_Basis pw;
    std::vector<int> ixyz2ipw;
    double lat0 = 1.8897261254578281;
    double cubic_edge = 10.0;
};

void build_rho_grid(RhoGrid &rg)
{
    const double b = ModuleBase::TWO_PI / rg.lat0;
    rg.pw.nx = 7;
    rg.pw.ny = 7;
    rg.pw.nz = 7;
    rg.pw.nxyz = 343;
    rg.pw.fftny = 7;
    rg.pw.fftnx = 7;
    rg.pw.fftnz = 7;
    rg.pw.fftnxyz = 343;
    rg.pw.gamma_only = false;
    rg.pw.G = ModuleBase::Matrix3(b, 0, 0, 0, b, 0, 0, 0, b);
    rg.pw.ggecut = 16.0 * b * b / 4.0; // the 4*ecutwfc ball, ~2 shells
    // FillSticks pattern: enumerate the box, keep the (ix, iy) columns
    // intersecting the ball, fill the z runs
    std::vector<int> is2fftixy;
    std::vector<int> ig2isz;
    auto wrap = [](int i, int n) { return (i > n / 2) ? i - n : i; };
    for (int ix0 = 0; ix0 < 7; ++ix0)
    {
        for (int iy0 = 0; iy0 < 7; ++iy0)
        {
            const int wix = wrap(ix0, 7);
            const int wiy = wrap(iy0, 7);
            bool has = false;
            for (int iz0 = 0; iz0 < 7; ++iz0)
            {
                const int wiz = wrap(iz0, 7);
                const double g2 = (wix * wix + wiy * wiy + wiz * wiz) * b * b;
                if (g2 <= rg.pw.ggecut)
                {
                    has = true;
                    break;
                }
            }
            if (!has)
            {
                continue;
            }
            const int is = static_cast<int>(is2fftixy.size());
            is2fftixy.push_back(ix0 * 7 + iy0);
            for (int iz0 = 0; iz0 < 7; ++iz0)
            {
                const int wiz = wrap(iz0, 7);
                const double g2 = (wix * wix + wiy * wiy + wiz * wiz) * b * b;
                if (g2 <= rg.pw.ggecut)
                {
                    ig2isz.push_back(is * 7 + iz0);
                }
            }
        }
    }
    rg.pw.nst = static_cast<int>(is2fftixy.size());
    rg.pw.npw = static_cast<int>(ig2isz.size());
    rg.pw.is2fftixy = new int[rg.pw.nst];
    rg.pw.ig2isz = new int[rg.pw.npw];
    for (int i = 0; i < rg.pw.nst; ++i)
    {
        rg.pw.is2fftixy[i] = is2fftixy[i];
    }
    for (int i = 0; i < rg.pw.npw; ++i)
    {
        rg.pw.ig2isz[i] = ig2isz[i];
    }
    // the grid -> G-list map of the rhog_symmetry callers
    rg.ixyz2ipw.assign(rg.pw.fftnxyz, -1);
    for (int ig = 0; ig < rg.pw.npw; ++ig)
    {
        const int isz = rg.pw.ig2isz[ig];
        const int iz = isz % 7;
        const int is = isz / 7;
        const int ixy = rg.pw.is2fftixy[is];
        const int ix = ixy / 7;
        const int iy = ixy % 7;
        rg.ixyz2ipw[(ix * rg.pw.fftny + iy) * rg.pw.fftnz + iz] = ig;
    }
}
} // namespace

TEST(DFPTRhogRotate, GaussianDensityMapsToTheRotatedCenter)
{
    // the convention oracle: a density f(r) = exp(-|r - r0|^2 / 2 s^2)
    // has G-space coefficients c(n) ~ exp(-2 pi i n . r0_frac) rad(n) with
    // rad rotation-invariant, so the {R|t} image of f is the Gaussian at
    // {R|t} r0 = R r0 + t and the rotated coefficients must satisfy
    // c'(m) = c(G) exp(-2 pi i m . t) with m = kg * G (integer grid
    // rotation). The cubic ops are orthogonal so m . (R r0) = G . r0 and
    // the radial factor cancels.
    RhoGrid rg;
    build_rho_grid(rg);
    const double b = ModuleBase::TWO_PI / rg.lat0;
    const double edge = rg.cubic_edge;
    // a few off-center Gaussian positions (fractional)
    const std::vector<ModuleBase::Vector3<double>> centers = {ModuleBase::Vector3<double>(0.13, 0.21, 0.34),
        ModuleBase::Vector3<double>(0.05, 0.27, 0.11), ModuleBase::Vector3<double>(0.22, 0.08, 0.41)};
    // ops: C4z, the xy mirror, inversion, and a C2 with a fractional
    // translation (any t is a valid probe for the rotation primitive)
    const std::vector<ModuleBase::Matrix3> ops = {ModuleBase::Matrix3(0, -1, 0, 1, 0, 0, 0, 0, 1),
        ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, -1), ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1),
        ModuleBase::Matrix3(0, 1, 0, 1, 0, 0, 0, 0, -1)};
    const std::vector<ModuleBase::Vector3<double>> trans = {ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.0, 0.0, 0.0), ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.25, 0.0, 0.125)};
    const double sigma_frac2 = 0.02; // narrow but grid-resolvable
    for (size_t ic = 0; ic < centers.size(); ++ic)
    {
        for (size_t iop = 0; iop < ops.size(); ++iop)
        {
            const ModuleBase::Matrix3 &r = ops[iop];
            const ModuleBase::Vector3<double> &t = trans[iop];
            // expected center in fractional coordinates: r0' = r r0 + t
            const ModuleBase::Vector3<double> r0 = centers[ic];
            const ModuleBase::Vector3<double> expect_center(
                r.e11 * r0.x + r.e12 * r0.y + r.e13 * r0.z + t.x, r.e21 * r0.x + r.e22 * r0.y + r.e23 * r0.z + t.y,
                r.e31 * r0.x + r.e32 * r0.y + r.e33 * r0.z + t.z);
            std::vector<std::complex<double>> c_in(rg.pw.npw, std::complex<double>(0.0, 0.0));
            std::vector<std::complex<double>> c_out(rg.pw.npw, std::complex<double>(0.0, 0.0));
            // c(n) = exp(-2 pi i n . r0) exp(-sigma |n|^2) on the G-list
            for (int ixyz = 0; ixyz < rg.pw.fftnxyz; ++ixyz)
            {
                const int ipw = rg.ixyz2ipw[ixyz];
                if (ipw < 0)
                {
                    continue;
                }
                const int k = ixyz % rg.pw.fftnz;
                const int j = ((ixyz - k) / rg.pw.fftnz) % rg.pw.fftny;
                const int i = ((ixyz - k) / rg.pw.fftnz - j) / rg.pw.fftny;
                const int gx = (i > rg.pw.nx / 2 + 1) ? (i - rg.pw.nx) : i;
                const int gy = (j > rg.pw.ny / 2 + 1) ? (j - rg.pw.ny) : j;
                const int gz = (k > rg.pw.nz / 2 + 1) ? (k - rg.pw.nz) : k;
                const double arg = -ModuleBase::TWO_PI * (gx * r0.x + gy * r0.y + gz * r0.z);
                const double radial = std::exp(-sigma_frac2 * (gx * gx + gy * gy + gz * gz));
                c_in[ipw] = std::complex<double>(std::cos(arg), std::sin(arg)) * radial;
            }
            // the module stores the reciprocal rep kg = R^T for the
            // direct-space op R, and the primitive consumes that
            // convention; for the orthogonal cubic ops R^T = R^-1
            const ModuleBase::Matrix3 kg = ops[iop].Transpose();
            ModuleSymmetry::Symmetry::rhog_rotate_one(
                c_in.data(), c_out.data(), rg.pw.npw, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx,
                rg.pw.fftny, rg.pw.fftnz, kg, t);
            (void)edge;
            // verify: c_out(m) = exp(-2 pi i m . expect_center) radial(|m|),
            // scanning the grid points that carry coefficients
            for (int ixyz = 0; ixyz < rg.pw.fftnxyz; ++ixyz)
            {
                const int ipw = rg.ixyz2ipw[ixyz];
                if (ipw < 0)
                {
                    continue;
                }
                const int k = ixyz % rg.pw.fftnz;
                const int j = ((ixyz - k) / rg.pw.fftnz) % rg.pw.fftny;
                const int i = ((ixyz - k) / rg.pw.fftnz - j) / rg.pw.fftny;
                const int gx = (i > rg.pw.nx / 2 + 1) ? (i - rg.pw.nx) : i;
                const int gy = (j > rg.pw.ny / 2 + 1) ? (j - rg.pw.ny) : j;
                const int gz = (k > rg.pw.nz / 2 + 1) ? (k - rg.pw.nz) : k;
                const double arg =
                    -ModuleBase::TWO_PI * (gx * expect_center.x + gy * expect_center.y + gz * expect_center.z);
                const double radial = std::exp(-sigma_frac2 * (gx * gx + gy * gy + gz * gz));
                const std::complex<double> expect = std::complex<double>(std::cos(arg), std::sin(arg)) * radial;
                const double scale = std::max(1.0, std::abs(expect));
                EXPECT_NEAR(c_out[ipw].real(), expect.real(), 1.0e-9 * scale);
                EXPECT_NEAR(c_out[ipw].imag(), expect.imag(), 1.0e-9 * scale);
            }
        }
    }
}

TEST(DFPTModeProjection, IdentityOperationReproducesTheInput)
{
    // the identity op (identity gmatrix, zero gtrans, identity atom map)
    // projects every mode to itself: the joint projection degenerates to
    // the plain copy
    RhoGrid rg;
    build_rho_grid(rg);
    const int nmodes = 6;
    std::vector<std::vector<std::complex<double>>> modes_in(nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        modes_in[m].assign(rg.pw.npw, std::complex<double>(0.1 * m + 0.3, 0.05 * m - 0.1));
        for (int ig = 0; ig < rg.pw.npw; ++ig)
        {
            modes_in[m][ig] += std::complex<double>(0.01 * ig, -0.02 * ig);
        }
    }
    ModuleDFPT::ModeOpImage identity;
    identity.rot_cart = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    identity.kg = identity.rot_cart.Transpose();
    identity.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    identity.image_atom = {0, 1};
    std::vector<std::vector<std::complex<double>>> modes_out;
    ModuleDFPT::project_drho_modes(
        modes_in, {identity}, modes_out, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny,
        rg.pw.fftnz);
    ASSERT_EQ(modes_out.size(), nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        for (int ig = 0; ig < rg.pw.npw; ++ig)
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
    RhoGrid rg;
    build_rho_grid(rg);
    // strictly C2z-odd coefficients: fx(G) = s(G) for G_x > 0 and
    // -s(-G) for G_x < 0 (any radial shape s); zero on G_x = 0
    std::vector<std::complex<double>> fx(rg.pw.npw, std::complex<double>(0.0, 0.0));
    for (int ixyz = 0; ixyz < rg.pw.fftnxyz; ++ixyz)
    {
        const int ipw = rg.ixyz2ipw[ixyz];
        if (ipw < 0)
        {
            continue;
        }
        const int k = ixyz % rg.pw.fftnz;
        const int j = ((ixyz - k) / rg.pw.fftnz) % rg.pw.fftny;
        const int i = ((ixyz - k) / rg.pw.fftnz - j) / rg.pw.fftny;
        const int gx = (i > rg.pw.nx / 2 + 1) ? (i - rg.pw.nx) : i;
        const int gy = (j > rg.pw.ny / 2 + 1) ? (j - rg.pw.ny) : j;
        const int gz = (k > rg.pw.nz / 2 + 1) ? (k - rg.pw.nz) : k;
        if (gx > 0)
        {
            const double r = std::sqrt(gx * gx + gy * gy + gz * gz);
            fx[ipw] = std::complex<double>(0.3, 0.1) * std::exp(-0.1 * r);
        }
    }
    // the G_x < 0 half: -s(-G) requires finding the -G slot for each
    // G_x > 0 coefficient
    for (int ixyz = 0; ixyz < rg.pw.fftnxyz; ++ixyz)
    {
        const int ipw = rg.ixyz2ipw[ixyz];
        if (ipw < 0)
        {
            continue;
        }
        const int k = ixyz % rg.pw.fftnz;
        const int j = ((ixyz - k) / rg.pw.fftnz) % rg.pw.fftny;
        const int i = ((ixyz - k) / rg.pw.fftnz - j) / rg.pw.fftny;
        const int gx = (i > rg.pw.nx / 2 + 1) ? (i - rg.pw.nx) : i;
        if (gx <= 0)
        {
            continue;
        }
        const int gy = (j > rg.pw.ny / 2 + 1) ? (j - rg.pw.ny) : j;
        const int gz = (k > rg.pw.nz / 2 + 1) ? (k - rg.pw.nz) : k;
        // the -G grid point
        const int im = ((7 - gx) % 7);
        const int jm = ((7 - gy) % 7);
        const int km = ((7 - gz) % 7);
        const int ixyz_neg = (im * rg.pw.fftny + jm) * rg.pw.fftnz + km;
        const int ipw_neg = rg.ixyz2ipw[ixyz_neg];
        ASSERT_GE(ipw_neg, 0) << "the -G slot must be in the G-list";
        fx[ipw_neg] = -fx[ipw];
    }
    // fy = the C4z image through the machinery
    std::vector<std::complex<double>> fy(rg.pw.npw, std::complex<double>(0.0, 0.0));
    {
        ModuleBase::Matrix3 c4z(0, -1, 0, 1, 0, 0, 0, 0, 1);
        ModuleSymmetry::Symmetry::rhog_rotate_one(
            fx.data(), fy.data(), rg.pw.npw, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny,
            rg.pw.fftnz, c4z.Transpose(), ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    }
    // the z mode: R e_z = e_z under C4z, so the covariant partner is the
    // projection of fx onto the z-invariant subspace; the C2z-odd base
    // has zero z component, so fz = 0 completes the 3N basis
    std::vector<std::complex<double>> fz(rg.pw.npw, std::complex<double>(0.0, 0.0));
    std::vector<std::vector<std::complex<double>>> modes_in = {fx, fy, fz};
    ModuleDFPT::ModeOpImage eye;
    eye.rot_cart = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    eye.kg = eye.rot_cart;
    eye.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    eye.image_atom = {0};
    ModuleDFPT::ModeOpImage c4z;
    c4z.rot_cart = ModuleBase::Matrix3(0, -1, 0, 1, 0, 0, 0, 0, 1);
    c4z.kg = c4z.rot_cart.Transpose();
    c4z.gtrans_frac = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    c4z.image_atom = {0};
    std::vector<std::vector<std::complex<double>>> modes_out;
    ModuleDFPT::project_drho_modes(
        modes_in, {eye, c4z}, modes_out, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny,
        rg.pw.fftnz);
    for (int m = 0; m < 2; ++m)
    {
        for (int ig = 0; ig < rg.pw.npw; ++ig)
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
    RhoGrid rg;
    build_rho_grid(rg);
    const int nmodes = 6; // two atoms, full 3N basis
    // random-ish input
    std::vector<std::vector<std::complex<double>>> modes_in(nmodes);
    for (int m = 0; m < nmodes; ++m)
    {
        modes_in[m].assign(rg.pw.npw, std::complex<double>(0.0, 0.0));
        for (int ig = 0; ig < rg.pw.npw; ++ig)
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
    std::vector<std::vector<std::complex<double>>> p1;
    ModuleDFPT::project_drho_modes(
        modes_in, ops, p1, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny, rg.pw.fftnz);
    std::vector<std::vector<std::complex<double>>> p2;
    ModuleDFPT::project_drho_modes(
        p1, ops, p2, rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny, rg.pw.fftnz);
    for (int m = 0; m < nmodes; ++m)
    {
        for (int ig = 0; ig < rg.pw.npw; ++ig)
        {
            EXPECT_NEAR(p2[m][ig].real(), p1[m][ig].real(), 1.0e-9);
            EXPECT_NEAR(p2[m][ig].imag(), p1[m][ig].imag(), 1.0e-9);
        }
    }
}

namespace
{

int fft_index(int value, int n) { return (value % n + n) % n; }

} // namespace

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
        input.data(), output.data(), ngrid, mapping.data(), n, n, n, n, n, n, inversion, translation);
    const double argument = -ModuleBase::TWO_PI * 3.0 * translation.x;
    const std::complex<double> expected = input[source] * std::polar(1.0, argument);
    const double error = std::abs(output[target] - expected);
    EXPECT_NEAR(error, 0.0, 1.0e-12);
}
