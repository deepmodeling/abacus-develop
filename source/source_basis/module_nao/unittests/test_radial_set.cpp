#include "source_basis/module_nao/atomic_radials.h"

#include "source_basis/module_ao/orb_atomic.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "gtest/gtest.h"

TEST(RadialSet, CommonCutoffForZeroPaddedChannels)
{
    AtomicRadials radials;
    radials.build("support/padded.orb");
    ASSERT_DOUBLE_EQ(radials.chi(0, 0).rcut(), 1.0);
    ASSERT_DOUBLE_EQ(radials.chi(0, 1).rcut(), 0.75);

    Numerical_Orbital_Lm single;
    radials.chi(0, 1).to_numerical_orbital_lm(single, 21, 0.1);
    EXPECT_DOUBLE_EQ(single.getRcut(), 0.75);

    Numerical_Orbital orbital;
    radials.to_numerical_orbital(orbital, 21, 0.1);
    ASSERT_EQ(orbital.getTotal_nchi(), 2);
    EXPECT_DOUBLE_EQ(orbital.getRcut(), 1.0);
    for (int i = 0; i < 2; ++i)
    {
        const Numerical_Orbital_Lm &channel = orbital.chi()[i];
        ASSERT_EQ(channel.getNr(), 9);
        EXPECT_DOUBLE_EQ(channel.getRcut(), 1.0);
        for (int ir = 0; ir < channel.getNr(); ++ir)
        {
            EXPECT_DOUBLE_EQ(channel.getPsi(ir), radials.chi(0, i).rvalue(ir));
        }
    }
}
