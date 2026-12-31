#include "source_basis/module_nao/radial_set.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace
{
constexpr int s_wave = 0;
constexpr int p_wave = 1;
constexpr int first = 0;
constexpr int second = 1;
constexpr int bare = 0;       // psi(r)
constexpr int r_weighted = 1; // r * psi(r)
constexpr double mesh_dr = 0.125;

// Number of zetas for l = 0, 1, ...
const std::vector<int> no_shell = {0};
const std::vector<int> one_s = {1};
const std::vector<int> two_s = {2};
const std::vector<int> s_and_p = {1, 1};

// Diffuse orbitals vanish at 1 Bohr and compact ones at 0.75 Bohr. The 11-point
// arrays carry the trailing zeros of a shared orbital-file mesh.
const std::vector<double> diffuse_s = {1.0, 0.97, 0.9, 0.8, 0.65, 0.45, 0.25, 0.1, 0.0, 0.0, 0.0};
const std::vector<double> diffuse_p = {0.0, 0.3, 0.55, 0.7, 0.65, 0.45, 0.25, 0.1, 0.0, 0.0, 0.0};
const std::vector<double> compact_s = {1.0, 0.9, 0.65, 0.3, -0.1, -0.05, 0.0, 0.0, 0.0, 0.0, 0.0};
const std::vector<double> short_s = {1.0, 0.9, 0.65, 0.3, -0.1, -0.05, 0.0};
const std::vector<double> short_p = {0.0, 0.4, 0.6, 0.45, 0.2, 0.05, 0.0};

/// Shells that keep their own meshes. rcut_max_ stays unset, as in the on-site AtomicRadials builder.
class ShellRadials : public RadialSet
{
  public:
    ShellRadials(const std::vector<int> &nzeta, const std::vector<NumericalRadial> &shells)
    {
        const int nl = nzeta.size();
        symbol_ = "X";
        lmax_ = nl - 1;
        nchi_ = shells.size();
        nzeta_ = new int[nl];
        for (int l = 0; l < nl; ++l)
        {
            nzeta_[l] = nzeta[l];
            nzeta_max_ = std::max(nzeta_max_, nzeta_[l]);
        }
        chi_ = new NumericalRadial[nchi_];
        for (int i = 0; i < nchi_; ++i)
        {
            chi_[i] = shells[i];
        }
        indexing();
    }
    ShellRadials *clone() const override { return new ShellRadials(*this); }
};

NumericalRadial make_shell(
    const int l,
    const int izeta,
    const std::vector<double> &psi,
    const double dr,
    const int weight)
{
    const int ngrid = psi.size();
    std::vector<double> radius(ngrid);
    for (int ir = 0; ir < ngrid; ++ir)
    {
        radius[ir] = ir * dr;
    }
    const bool in_r_space = true;
    const double *grid = radius.data();
    const double *rvalue = psi.data();
    NumericalRadial shell;
    shell.build(l, in_r_space, ngrid, grid, rvalue, weight, izeta);
    return shell;
}

void to_legacy(const RadialSet &radials, Numerical_Orbital &phi)
{
    const int nk = 51;
    const double dk = 0.1;
    const bool plot = false;
    const bool forces = false;
    radials.to_numerical_orbital(phi, nk, dk, plot, forces);
}

void check_channel(const Numerical_Orbital_Lm &channel, const NumericalRadial &shell)
{
    const int l = channel.getL();
    const int l_ref = shell.l();
    EXPECT_EQ(l, l_ref);
    const int izeta = channel.getChi();
    const int izeta_ref = shell.izeta();
    EXPECT_EQ(izeta, izeta_ref);

    // resize() drops zeros past the common cutoff or pads a shorter mesh up to it.
    const int nr = 9;
    const double cutoff = 1.0;
    const double *psi_begin = shell.rvalue();
    const double *psi_end = psi_begin + shell.nr();
    std::vector<double> psi_ref(psi_begin, psi_end);
    psi_ref.resize(nr);
    const std::vector<double> rab_ref(nr, mesh_dr);

    const double rcut = channel.getRcut();
    EXPECT_EQ(rcut, cutoff);
    const std::vector<double> &psi = channel.get_psi();
    EXPECT_EQ(psi, psi_ref);
    const std::vector<double> &rab = channel.get_rab();
    EXPECT_EQ(rab, rab_ref);

    // Gint reads the uniform tables up to the common cutoff.
    const std::size_t npsi = channel.psi_uniform.size();
    const std::size_t ndpsi = channel.dpsi_uniform.size();
    const double span = npsi * channel.dr_uniform;
    ASSERT_GT(span, cutoff);
    EXPECT_EQ(ndpsi, npsi);
    const int stride = 125; // mesh_dr / dr_uniform
    const double tol = 1e-12;
    for (int ir = 0; ir < nr; ++ir)
    {
        const int iu = ir * stride;
        const double tabulated = channel.psi_uniform[iu];
        const double expected = psi_ref[ir];
        EXPECT_NEAR(tabulated, expected, tol);
    }
}

void check_export(const std::vector<int> &nzeta, const std::vector<NumericalRadial> &shells)
{
    const ShellRadials radials(nzeta, shells);
    Numerical_Orbital phi;
    to_legacy(radials, phi);

    const double cutoff = 1.0;
    const double rcut = phi.getRcut();
    EXPECT_EQ(rcut, cutoff);
    const int lmax = phi.getLmax();
    const int lmax_ref = nzeta.size() - 1;
    ASSERT_EQ(lmax, lmax_ref);
    for (int l = 0; l <= lmax; ++l)
    {
        const int nchi = phi.getNchi(l);
        const int nchi_ref = nzeta[l];
        ASSERT_EQ(nchi, nchi_ref);
    }
    for (const NumericalRadial &shell : shells)
    {
        const int l = shell.l();
        const int izeta = shell.izeta();
        const Numerical_Orbital_Lm &channel = phi.PhiLN(l, izeta);
        check_channel(channel, shell);
    }
}

void expect_quit(const std::vector<int> &nzeta, const std::vector<NumericalRadial> &shells, const std::string &message)
{
    const int quit_code = 1;
    const testing::ExitedWithCode quit_status(quit_code);
    const ShellRadials radials(nzeta, shells);
    Numerical_Orbital phi;
    // WARNING_QUIT reports on stdout, while EXPECT_EXIT matches stderr.
    std::streambuf *err_buf = std::cerr.rdbuf();
    EXPECT_EXIT(
        {
            std::cout.rdbuf(err_buf);
            to_legacy(radials, phi);
        },
        quit_status, message);
}
} // namespace

TEST(RadialSet, SharedMesh)
{
    const NumericalRadial compact_1s = make_shell(s_wave, first, compact_s, mesh_dr, bare);
    const NumericalRadial diffuse_2s = make_shell(s_wave, second, diffuse_s, mesh_dr, bare);
    check_export(two_s, {compact_1s, diffuse_2s});

    const NumericalRadial diffuse_1s = make_shell(s_wave, first, diffuse_s, mesh_dr, bare);
    const NumericalRadial compact_2s = make_shell(s_wave, second, compact_s, mesh_dr, bare);
    check_export(two_s, {diffuse_1s, compact_2s});
}

TEST(RadialSet, ShorterMesh)
{
    const NumericalRadial compact_1s = make_shell(s_wave, first, short_s, mesh_dr, bare);
    const NumericalRadial diffuse_2p = make_shell(p_wave, first, diffuse_p, mesh_dr, bare);
    check_export(s_and_p, {compact_1s, diffuse_2p});

    const NumericalRadial diffuse_1s = make_shell(s_wave, first, diffuse_s, mesh_dr, bare);
    const NumericalRadial compact_2p = make_shell(p_wave, first, short_p, mesh_dr, bare);
    check_export(s_and_p, {diffuse_1s, compact_2p});
}

TEST(RadialSet, NoOrbitals)
{
    std::vector<NumericalRadial> shells;
    const ShellRadials radials(no_shell, shells);
    Numerical_Orbital phi;
    to_legacy(radials, phi);
    const bool no_channels = phi.chi().empty();
    EXPECT_TRUE(no_channels);
}

TEST(RadialSetDeathTest, MissingGrid)
{
    const NumericalRadial diffuse = make_shell(s_wave, first, diffuse_s, mesh_dr, bare);
    NumericalRadial gridless;
    expect_quit(two_s, {diffuse, gridless}, "Missing radial grid");
}

TEST(RadialSetDeathTest, WeightedOrbital)
{
    const NumericalRadial diffuse = make_shell(s_wave, first, diffuse_s, mesh_dr, bare);
    const NumericalRadial weighted = make_shell(s_wave, second, compact_s, mesh_dr, r_weighted);
    expect_quit(two_s, {diffuse, weighted}, "Expected unweighted orbitals");
}

TEST(RadialSetDeathTest, ZeroCutoff)
{
    const int ngrid = 11;
    const std::vector<double> zeros(ngrid);
    const NumericalRadial vanishing = make_shell(s_wave, first, zeros, mesh_dr, bare);
    expect_quit(one_s, {vanishing}, "The orbital cutoff must be positive");
}

TEST(RadialSetDeathTest, MismatchedGrids)
{
    // The mismatch sits in the first channel, so the forked child exits before any OpenMP region.
    const double fine_dr = 0.1;
    const NumericalRadial compact = make_shell(s_wave, first, compact_s, fine_dr, bare);
    const NumericalRadial diffuse = make_shell(s_wave, second, diffuse_s, mesh_dr, bare);
    expect_quit(two_s, {compact, diffuse}, "Radial grids do not match");
}
