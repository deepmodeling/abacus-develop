#include "source_estate/module_pot/pot_sep.h"
#include "source_basis/module_pw/pw_basis.h"

#include "gtest/gtest.h"

#include <vector>

TEST(PotSepTest, ObservesPotentialGeneratedAfterConstructionAndReallocation)
{
    ModulePW::PW_Basis rho_basis;
    rho_basis.nrxx = 3;
    std::vector<double> vsep_r;
    elecstate::PotSep potential(&rho_basis, vsep_r);

    // PW generates the real-space potential after constructing the consumer.
    vsep_r = {1.0, -2.0, 0.5};
    std::vector<double> fixed_v = {4.0, 5.0, 6.0};
    potential.cal_fixed_v(fixed_v.data());
    EXPECT_DOUBLE_EQ(fixed_v[0], 5.0);
    EXPECT_DOUBLE_EQ(fixed_v[1], 3.0);
    EXPECT_DOUBLE_EQ(fixed_v[2], 6.5);

    // Regeneration may replace the vector's storage without replacing the vector.
    const std::vector<double>::size_type next_capacity = vsep_r.capacity() + 1;
    vsep_r.reserve(next_capacity);
    vsep_r = {-3.0, 2.0, 1.5};
    fixed_v = {4.0, 5.0, 6.0};
    potential.cal_fixed_v(fixed_v.data());
    EXPECT_DOUBLE_EQ(fixed_v[0], 1.0);
    EXPECT_DOUBLE_EQ(fixed_v[1], 7.0);
    EXPECT_DOUBLE_EQ(fixed_v[2], 7.5);
}
