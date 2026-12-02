#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "source_base/constants.h"
#include "source_base/matrix3.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>
#include <vector>

namespace
{

/// fcc primitive lattice with cubic side a = 1 (lat0 = 1 units), the
/// diamond-structure cell of the production Si cases
ModuleBase::Matrix3 fcc_latvec() { return ModuleBase::Matrix3(0.0, 0.5, 0.5, 0.5, 0.0, 0.5, 0.5, 0.5, 0.0); }

/// the 48 signed-permutation cartesian rotations (the Oh point group)
std::vector<ModuleBase::Matrix3> cubic_cartesian_ops()
{
    std::vector<ModuleBase::Matrix3> ops;
    const int rows[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}};
    for (int p = 0; p < 6; ++p)
    {
        for (int sx = 1; sx >= -1; sx -= 2)
        {
            for (int sy = 1; sy >= -1; sy -= 2)
            {
                for (int sz = 1; sz >= -1; sz -= 2)
                {
                    const int signs[3] = {sx, sy, sz};
                    double m[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                    for (int i = 0; i < 3; ++i)
                    {
                        m[i * 3 + rows[p][i]] = signs[i];
                    }
                    ops.push_back(ModuleBase::Matrix3(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]));
                }
            }
        }
    }
    return ops;
}

/// the Oh rotations expressed in the fcc primitive fractional basis
/// (integer matrices, the gmatrix convention of the symmetry module)
std::vector<ModuleBase::Matrix3> fcc_gmatrices()
{
    const ModuleBase::Matrix3 lat = fcc_latvec();
    const ModuleBase::Matrix3 inv_lat = lat.Inverse();
    const std::vector<ModuleBase::Matrix3> ops = cubic_cartesian_ops();
    std::vector<ModuleBase::Matrix3> gm;
    for (const ModuleBase::Matrix3 &r : ops)
    {
        gm.push_back(lat * r * inv_lat);
    }
    return gm;
}

} // namespace

TEST(DFPTLittleGroup, GammaKeepsAllOperations)
{
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    const std::vector<int> group = ModuleDFPT::little_group_of_q(fcc_latvec(), gm.data(), gm.size(), q);
    EXPECT_EQ(group.size(), gm.size());
}

TEST(DFPTLittleGroup, LPointLittleGroupIsD3dOfTwelve)
{
    // L = (pi/a)(-1, 1, 1) with a = 1: the little group including time
    // reversal is D3d (12 operations); the dot-product reciprocal test
    // must reject C2y, whose cartesian difference (1, 0, -1)*2pi/a is
    // integral but not a reciprocal-lattice vector
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(-M_PI, M_PI, M_PI);
    const std::vector<int> group = ModuleDFPT::little_group_of_q(fcc_latvec(), gm.data(), gm.size(), q);
    EXPECT_EQ(group.size(), 12u);
    // the identity operation is always a member
    bool has_identity = false;
    for (const int iop : group)
    {
        if (std::abs(gm[iop].e11 - 1.0) < 1.0e-12 && std::abs(gm[iop].e22 - 1.0) < 1.0e-12 &&
            std::abs(gm[iop].e33 - 1.0) < 1.0e-12)
        {
            has_identity = true;
        }
    }
    EXPECT_TRUE(has_identity);
}

TEST(DFPTLittleGroup, XPointLittleGroupIsD4hOfSixteen)
{
    // X = (0, 2pi/a, 0) with a = 1: the little group including time
    // reversal is D4h (16 operations: the maps with the y column +-y)
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.0, 2.0 * M_PI, 0.0);
    const std::vector<int> group = ModuleDFPT::little_group_of_q(fcc_latvec(), gm.data(), gm.size(), q);
    EXPECT_EQ(group.size(), 16u);
}

TEST(DFPTLittleGroup, GenericQKeepsIdentityAndInversionTimesTR)
{
    // for a generic q the unitary branch keeps only the identity, but the
    // antiunitary branch always admits inversion combined with time
    // reversal ((theta*i) q = q for every q), so the gray little group of
    // any q has at least two members
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(1.234, -0.567, 0.891);
    const std::vector<int> group = ModuleDFPT::little_group_of_q(fcc_latvec(), gm.data(), gm.size(), q);
    EXPECT_EQ(group.size(), 2u);
    EXPECT_EQ(group.front(), 0);
}

TEST(DFPTLittleGroup, EmptyInputIsEmptyOutput)
{
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    const std::vector<int> group = ModuleDFPT::little_group_of_q(fcc_latvec(), nullptr, 0, q);
    EXPECT_TRUE(group.empty());
}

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
                c_in.data(), c_out.data(), rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny,
                rg.pw.fftnz, kg, t);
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

namespace
{
/// the 2x2x2 Gamma-centered mesh in fractional coordinates (the Si cases)
std::vector<ModuleBase::Vector3<double>> mesh_2x2x2()
{
    std::vector<ModuleBase::Vector3<double>> mesh;
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            for (int k = 0; k < 2; ++k)
            {
                mesh.push_back(ModuleBase::Vector3<double>(i * 0.5, j * 0.5, k * 0.5));
            }
        }
    }
    return mesh;
}

/// sorted orbit sizes of a pair list, plus the total (must equal the mesh)
std::vector<int> orbit_sizes(const std::vector<ModuleDFPT::KQPair> &pairs)
{
    std::vector<int> sizes;
    for (const ModuleDFPT::KQPair &p : pairs)
    {
        sizes.push_back(p.orbit_size);
    }
    std::sort(sizes.begin(), sizes.end(), std::greater<int>());
    return sizes;
}

} // namespace

TEST(DFPTKqPairs, GammaReproducesTheStandardIbzReduction)
{
    // q = 0 with the full group: the pairs degenerate to (k, k) and the
    // orbit reduction must reproduce the production k-mesh IBZ of the
    // 2x2x2 fcc mesh: Gamma (1) + L star (4) + X star (3)
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(fcc_latvec(), gm.data(), gm.size(), q, mesh_2x2x2());
    ASSERT_EQ(pairs.size(), 3u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 4);
    EXPECT_EQ(sizes[1], 3);
    EXPECT_EQ(sizes[2], 1);
    // the Gamma representative is present with the singleton orbit
    bool has_gamma = false;
    for (const ModuleDFPT::KQPair &p : pairs)
    {
        if (p.k_frac.x == 0.0 && p.k_frac.y == 0.0 && p.k_frac.z == 0.0)
        {
            has_gamma = true;
            EXPECT_EQ(p.orbit_size, 1);
        }
        // kq = k at q = 0
        EXPECT_DOUBLE_EQ(p.kq_frac.x, p.k_frac.x);
        EXPECT_DOUBLE_EQ(p.kq_frac.y, p.k_frac.y);
        EXPECT_DOUBLE_EQ(p.kq_frac.z, p.k_frac.z);
    }
    EXPECT_TRUE(has_gamma);
}

TEST(DFPTKqPairs, LPointReducesUnderTheD3dUnitaryGroup)
{
    // q = L = (1/2, 0, 0) fractional: the unitary little co-group is D3d
    // (12 operations) and the 8-point mesh reduces to 4 pairs with orbit
    // sizes 3, 3, 1, 1 (independently derived by brute force)
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.5, 0.0, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(fcc_latvec(), gm.data(), gm.size(), q, mesh_2x2x2());
    ASSERT_EQ(pairs.size(), 4u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 3);
    EXPECT_EQ(sizes[1], 3);
    EXPECT_EQ(sizes[2], 1);
    EXPECT_EQ(sizes[3], 1);
    // every pair carries the k + q arithmetic
    for (const ModuleDFPT::KQPair &p : pairs)
    {
        ModuleBase::Vector3<double> expect = p.k_frac + q;
        for (int c = 0; c < 3; ++c)
        {
            double v = (c == 0) ? expect.x : ((c == 1) ? expect.y : expect.z);
            v -= std::floor(v + 1.0e-9);
            if (std::abs(v - 1.0) < 1.0e-9)
            {
                v = 0.0;
            }
            const double got = (c == 0) ? p.kq_frac.x : ((c == 1) ? p.kq_frac.y : p.kq_frac.z);
            EXPECT_NEAR(got, v, 1.0e-9);
        }
    }
}

TEST(DFPTKqPairs, XPointReducesUnderTheD4hUnitaryGroup)
{
    // q = X = (1/2, 1/2, 0) fractional: the unitary little co-group is
    // D4h (16 operations) and the mesh reduces to 4 pairs with orbit
    // sizes 4, 2, 1, 1
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.5, 0.5, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(fcc_latvec(), gm.data(), gm.size(), q, mesh_2x2x2());
    ASSERT_EQ(pairs.size(), 4u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 4);
    EXPECT_EQ(sizes[1], 2);
    EXPECT_EQ(sizes[2], 1);
    EXPECT_EQ(sizes[3], 1);
}

TEST(DFPTKqPairs, GenericQKeepsTheFullMesh)
{
    // a generic q has the trivial unitary little co-group: every mesh
    // point is its own representative with weight 1
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.123, 0.045, 0.311);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(fcc_latvec(), gm.data(), gm.size(), q, mesh_2x2x2());
    ASSERT_EQ(pairs.size(), mesh_2x2x2().size());
    for (const ModuleDFPT::KQPair &p : pairs)
    {
        EXPECT_EQ(p.orbit_size, 1);
    }
}

TEST(DFPTKqPairs, EmptyInputsAreEmptyOutputs)
{
    const std::vector<ModuleBase::Matrix3> gm = fcc_gmatrices();
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    EXPECT_TRUE(ModuleDFPT::kq_pair_reps(fcc_latvec(), nullptr, 0, q, mesh_2x2x2()).empty());
    EXPECT_TRUE(ModuleDFPT::kq_pair_reps(fcc_latvec(), gm.data(), gm.size(), q, {}).empty());
}

namespace
{

/// hexagonal primitive lattice with lat != lat^T (the basis-asymmetry
/// discriminator the fcc tests cannot exercise)
ModuleBase::Matrix3 hex_latvec()
{
    const double c_over_a = 1.6;
    return ModuleBase::Matrix3(1.0, 0.0, 0.0, -0.5, 0.5 * std::sqrt(3.0), 0.0, 0.0, 0.0, c_over_a);
}

/// the 12 cartesian rotations of the C6v point group (6-fold about z and
/// the vertical mirrors composed with the horizontal flip)
std::vector<ModuleBase::Matrix3> hex_cartesian_ops()
{
    std::vector<ModuleBase::Matrix3> ops;
    for (int n = 0; n < 6; ++n)
    {
        const double th = n * M_PI / 3.0;
        const double c = std::cos(th);
        const double s = std::sin(th);
        const ModuleBase::Matrix3 rz(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0);
        ops.push_back(rz);
        ops.push_back(
            ModuleBase::Matrix3(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0) *
            ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0));
    }
    return ops;
}

/// the hexagonal operations in the fractional basis, in EITHER the test
/// convention lat R lat^-1 (dir = +1) or the production convention
/// lat R^T lat^-1 (dir = -1): the two differ for non-symmetric bases
std::vector<ModuleBase::Matrix3> hex_gmatrices(int dir)
{
    const ModuleBase::Matrix3 lat = hex_latvec();
    const ModuleBase::Matrix3 inv_lat = lat.Inverse();
    const std::vector<ModuleBase::Matrix3> ops = hex_cartesian_ops();
    std::vector<ModuleBase::Matrix3> gm;
    for (const ModuleBase::Matrix3 &r : ops)
    {
        if (dir > 0)
        {
            gm.push_back(lat * r * inv_lat);
        }
        else
        {
            gm.push_back(lat * r.Transpose() * inv_lat);
        }
    }
    return gm;
}

/// the 3x3x2 Gamma-centered mesh in fractional coordinates: its orbits
/// under C6v wrap by reciprocal-lattice vectors (e.g. (1/3, 1/3) <->
/// (2/3, 2/3)), which is what the mod-lattice membership must catch
std::vector<ModuleBase::Vector3<double>> mesh_3x3x2()
{
    std::vector<ModuleBase::Vector3<double>> mesh;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            for (int k = 0; k < 2; ++k)
            {
                mesh.push_back(ModuleBase::Vector3<double>(i / 3.0, j / 3.0, k / 2.0));
            }
        }
    }
    return mesh;
}

/// multiset key of a pair list for convention-robustness comparison
std::vector<std::string> pair_keys(const std::vector<ModuleDFPT::KQPair> &pairs)
{
    std::vector<std::string> keys;
    for (const ModuleDFPT::KQPair &p : pairs)
    {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(6) << p.k_frac.x << "," << p.k_frac.y << "," << p.k_frac.z << ","
            << p.orbit_size;
        keys.push_back(oss.str());
    }
    std::sort(keys.begin(), keys.end());
    return keys;
}

} // namespace

TEST(DFPTKqPairs, HexGammaReducesUnderC6vWithWrappingOrbits)
{
    // q = 0, full C6v: the 18-point mesh reduces to 6 pairs with orbit
    // sizes 6, 6, 2, 2, 1, 1 (brute-force derived); the 2-member orbits
    // of the interior points only close through the reciprocal-lattice
    // wrap, so this test locks the mod-lattice membership
    const std::vector<ModuleBase::Matrix3> gm = hex_gmatrices(1);
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(hex_latvec(), gm.data(), gm.size(), q, mesh_3x3x2());
    ASSERT_EQ(pairs.size(), 6u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 6);
    EXPECT_EQ(sizes[1], 6);
    EXPECT_EQ(sizes[2], 2);
    EXPECT_EQ(sizes[3], 2);
    EXPECT_EQ(sizes[4], 1);
    EXPECT_EQ(sizes[5], 1);
}

TEST(DFPTKqPairs, HexKPointReducesUnderTheLittleGroup)
{
    // q = K = (1/3, 1/3, 0): the unitary little co-group has 6 members
    // (C3 plus the mirrors fixing K) and the mesh reduces to 10 pairs
    // with orbit sizes 3, 3, 3, 3, then six singletons
    const std::vector<ModuleBase::Matrix3> gm = hex_gmatrices(1);
    const ModuleBase::Vector3<double> q(1.0 / 3.0, 1.0 / 3.0, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(hex_latvec(), gm.data(), gm.size(), q, mesh_3x3x2());
    ASSERT_EQ(pairs.size(), 10u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 3);
    EXPECT_EQ(sizes[1], 3);
    EXPECT_EQ(sizes[2], 3);
    EXPECT_EQ(sizes[3], 3);
    for (int i = 4; i < 10; ++i)
    {
        EXPECT_EQ(sizes[i], 1);
    }
}

TEST(DFPTKqPairs, HexMPointReducesUnderTheLittleGroup)
{
    // q = M = (1/2, 0, 0): the unitary little co-group has 4 members
    // and the mesh reduces to 10 pairs with orbit sizes 2 x 8, 1, 1
    const std::vector<ModuleBase::Matrix3> gm = hex_gmatrices(1);
    const ModuleBase::Vector3<double> q(0.5, 0.0, 0.0);
    const std::vector<ModuleDFPT::KQPair> pairs =
        ModuleDFPT::kq_pair_reps(hex_latvec(), gm.data(), gm.size(), q, mesh_3x3x2());
    ASSERT_EQ(pairs.size(), 10u);
    const std::vector<int> sizes = orbit_sizes(pairs);
    EXPECT_EQ(sizes[0], 2);
    for (int i = 0; i < 8; ++i)
    {
        EXPECT_EQ(sizes[i], 2);
    }
    EXPECT_EQ(sizes[8], 1);
    EXPECT_EQ(sizes[9], 1);
}

TEST(DFPTKqPairs, ProductionConventionInputMatchesTestConvention)
{
    // the production gmatrix form lat R^T lat^-1 and the test form
    // lat R lat^-1 differ by R <-> R^T, which is only the same matrix
    // set for symmetric bases (fcc); on the hexagonal lattice they are
    // genuinely different matrices, and the reconstruction must map
    // both onto valid rotations so the pair lists agree exactly
    const ModuleBase::Vector3<double> q(0.0, 0.0, 0.0);
    const std::vector<ModuleBase::Matrix3> gm_test = hex_gmatrices(1);
    const std::vector<ModuleBase::Matrix3> gm_prod = hex_gmatrices(-1);
    const std::vector<ModuleDFPT::KQPair> pairs_test =
        ModuleDFPT::kq_pair_reps(hex_latvec(), gm_test.data(), gm_test.size(), q, mesh_3x3x2());
    const std::vector<ModuleDFPT::KQPair> pairs_prod =
        ModuleDFPT::kq_pair_reps(hex_latvec(), gm_prod.data(), gm_prod.size(), q, mesh_3x3x2());
    EXPECT_EQ(pair_keys(pairs_test), pair_keys(pairs_prod));
}

TEST(DFPTLittleGroup, HexagonalLittleGroups)
{
    // Gamma keeps all 12 C6v operations; M = (1/2, 0, 0) is
    // time-reversal invariant so its union equals the 4-member unitary
    // co-group; K = (1/3, 1/3, 0) is not TR invariant and the
    // antiunitary branch doubles its 6 unitary members to 12
    // the little-group function takes CARTESIAN q (the fcc tests pass
    // (pi/a)-scale vectors); the hexagonal high-symmetry points are
    // converted through the reciprocal map 2pi latvec^-1
    const std::vector<ModuleBase::Matrix3> gm = hex_gmatrices(1);
    const ModuleBase::Matrix3 recip = hex_latvec().Inverse() * ModuleBase::TWO_PI;
    const ModuleBase::Vector3<double> qg(0.0, 0.0, 0.0);
    EXPECT_EQ(ModuleDFPT::little_group_of_q(hex_latvec(), gm.data(), gm.size(), qg).size(), 12u);
    const ModuleBase::Vector3<double> qm = recip * ModuleBase::Vector3<double>(0.5, 0.0, 0.0);
    EXPECT_EQ(ModuleDFPT::little_group_of_q(hex_latvec(), gm.data(), gm.size(), qm).size(), 4u);
    const ModuleBase::Vector3<double> qk = recip * ModuleBase::Vector3<double>(1.0 / 3.0, 1.0 / 3.0, 0.0);
    EXPECT_EQ(ModuleDFPT::little_group_of_q(hex_latvec(), gm.data(), gm.size(), qk).size(), 12u);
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
            fx.data(), fy.data(), rg.ixyz2ipw.data(), rg.pw.nx, rg.pw.ny, rg.pw.nz, rg.pw.fftnx, rg.pw.fftny,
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
