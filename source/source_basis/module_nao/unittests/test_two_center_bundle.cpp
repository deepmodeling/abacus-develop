#include "source_basis/module_nao/two_center_bundle.h"

#include "gtest/gtest.h"

#include <cstddef>

TEST(TwoCenterBundle, CommonCutoffForZeroPaddedProjectors)
{
    TwoCenterBundle bundle;
    bundle.orb_.reset(new RadialCollection);
    bundle.orb_->build(0, 1, 1.0, 0.1, 0.125);
    std::string descriptor_file = "support/padded_projectors.orb";
    bundle.build_alpha(1, &descriptor_file);
    const RadialSet &projectors = (*bundle.alpha_)(0);
    ASSERT_DOUBLE_EQ(projectors.chi(0, 0).rcut(), 1.0);
    ASSERT_DOUBLE_EQ(projectors.chi(0, 1).rcut(), 0.75);

    LCAO_Orbitals orb;
    bundle.to_LCAO_Orbitals(orb, 25.0, 0.1, 0.01, 2.5, false, false);

    const Numerical_Orbital &alpha = orb.Alpha[0];
    ASSERT_EQ(alpha.getNchi(0), 2);
    EXPECT_DOUBLE_EQ(alpha.getRcut(), 1.0);
    for (int izeta = 0; izeta < 2; ++izeta)
    {
        const Numerical_Orbital_Lm &channel = alpha.PhiLN(0, izeta);
        ASSERT_EQ(channel.getNr(), 9);
        EXPECT_DOUBLE_EQ(channel.getRcut(), 1.0);
        const NumericalRadial &radial = projectors.chi(0, izeta);
        for (int ir = 0; ir < channel.getNr(); ++ir)
        {
            EXPECT_DOUBLE_EQ(channel.getRadial(ir), radial.rgrid(ir));
            EXPECT_DOUBLE_EQ(channel.getPsi(ir), radial.rvalue(ir));
        }
    }
}

namespace
{
constexpr int ntype = 1;
constexpr int itype = 0;
constexpr int l = 0;
constexpr int first = 0;
constexpr int last = 1;

void check_phi(const TwoCenterBundle &bundle, const int nr)
{
    const double ecut = 25.0;
    const double dk = 0.1;
    const double dr = 0.01;
    const double rmax = 25.0;
    const bool plot = false;
    const bool forces = true;
    LCAO_Orbitals orb;
    bundle.to_LCAO_Orbitals(orb, ecut, dk, dr, rmax, plot, forces);

    const RadialSet &radials = (*bundle.orb_)(itype);
    const Numerical_Orbital &phi = orb.Phi[itype];
    const double cutoff = radials.rcut_max();
    const double phi_cutoff = phi.getRcut();
    EXPECT_EQ(phi_cutoff, cutoff);
    const int nzeta = phi.getNchi(l);
    const int expected_nzeta = 2;
    ASSERT_EQ(nzeta, expected_nzeta);
    const Numerical_Orbital_Lm &last_phi = phi.PhiLN(l, last);
    const std::size_t n_uniform = last_phi.psi_uniform.size();
    const double span = n_uniform * orb.dr_uniform;
    EXPECT_GT(span, cutoff);
    for (int izeta = first; izeta <= last; ++izeta)
    {
        const Numerical_Orbital_Lm &channel = phi.PhiLN(l, izeta);
        const double rcut = channel.getRcut();
        const int ngrid = channel.getNr();
        const std::size_t npsi = channel.psi_uniform.size();
        const std::size_t ndpsi = channel.dpsi_uniform.size();
        EXPECT_EQ(rcut, cutoff);
        EXPECT_EQ(npsi, n_uniform);
        EXPECT_EQ(ndpsi, n_uniform);
        ASSERT_EQ(ngrid, nr);

        const NumericalRadial &radial = radials.chi(l, izeta);
        const int nsource = radial.nr();
        ASSERT_GE(nsource, nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            const double radius = channel.getRadial(ir);
            const double source_r = radial.rgrid(ir);
            EXPECT_DOUBLE_EQ(radius, source_r);
            const double psi = channel.getPsi(ir);
            const double expected = radial.rvalue(ir);
            EXPECT_EQ(psi, expected);
        }
    }
}
} // namespace

TEST(TwoCenterBundle, ShortOrbitalFirst)
{
    // The hydrogenic Li 1s is zero-padded to the extent of the 2s.
    const double charge = 3.0;
    const int nelec = 3;
    const bool screen = false;
    const double norm_tol = 1e-8;
    const std::string symbol = "Li";
    const std::string strategy = "energy";
    TwoCenterBundle bundle;
    bundle.orb_.reset(new RadialCollection);
    bundle.orb_->build(ntype, &charge, screen, &nelec, &symbol, norm_tol, &strategy);
    const RadialSet &radials = (*bundle.orb_)(itype);
    const double inner = radials.chi(l, first).rcut();
    const double outer = radials.chi(l, last).rcut();
    ASSERT_LT(inner, outer);
    const int nr = radials.chi(l, last).nr();
    check_phi(bundle, nr);
}

TEST(TwoCenterBundle, ShortOrbitalLast)
{
    const std::string file = "padded_projectors.orb";
    const std::string dir = "support/";
    TwoCenterBundle bundle;
    bundle.build_orb(ntype, &file, dir);
    const RadialSet &orbitals = (*bundle.orb_)(itype);
    const double outer = orbitals.chi(l, first).rcut();
    const double inner = orbitals.chi(l, last).rcut();
    ASSERT_GT(outer, inner);
    const int nr = 9; // Keep the first zero at 1 Bohr, discard the two trailing samples.
    check_phi(bundle, nr);
}
