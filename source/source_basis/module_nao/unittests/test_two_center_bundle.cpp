#include "source_basis/module_nao/two_center_bundle.h"

#include "gtest/gtest.h"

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
