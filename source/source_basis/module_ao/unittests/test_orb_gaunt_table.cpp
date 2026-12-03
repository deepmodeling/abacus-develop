#include "source_basis/module_ao/orb_gaunt_table.h"
#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <cmath>

TEST(OrbGauntTable, RetainsAllTabulatedCoefficients)
{
    ORB_gaunt_table table;
    const int lmax = 4;
    table.init_Gaunt_CH(lmax);
    table.init_Gaunt(lmax);
    for (int l1 = 0; l1 <= lmax; ++l1)
    {
        for (int m1 = 0; m1 <= 2 * l1; ++m1)
        {
            const int index1 = table.get_lm_index(l1, m1);
            for (int l2 = 0; l2 <= lmax; ++l2)
            {
                for (int m2 = 0; m2 <= 2 * l2; ++m2)
                {
                    const int index2 = table.get_lm_index(l2, m2);
                    const double* row = &table.Gaunt_Coefficients(index1, index2, 0);
                    for (int l3 = 0; l3 <= 2 * lmax; ++l3)
                    {
                        for (int m3 = 0; m3 <= 2 * l3; ++m3)
                        {
                            const int index3 = table.get_lm_index(l3, m3);
                            const double expected = table.Get_Gaunt_SH(l1, m1, l2, m2, l3, m3);
                            const double actual = table.Gaunt_Coefficients(index1, index2, index3);
                            EXPECT_DOUBLE_EQ(actual, expected);
                            EXPECT_DOUBLE_EQ(row[index3], expected);
                        }
                    }
                }
            }
        }
    }
    // The first two angular momenta stop at lmax; only the coupled one reaches 2*lmax.
    EXPECT_EQ(table.Gaunt_Coefficients.getBound1(), 25);
    EXPECT_EQ(table.Gaunt_Coefficients.getBound2(), 25);
    EXPECT_EQ(table.Gaunt_Coefficients.getBound3(), 81);
    EXPECT_LE(table.Gaunt_Coefficients.getSize(), 50625);
}

TEST(OrbGauntTable, AnalyticValuesAfterGrowingAndShrinking)
{
    ORB_gaunt_table table;
    const int limits[] = {0, 3, 1};
    const double normalization = ModuleBase::SQRT_INVERSE_FOUR_PI;
    const double tolerance = 1e-14;
    for (const int lmax : limits)
    {
        table.init_Gaunt_CH(lmax);
        table.init_Gaunt(lmax);
        for (int l = 0; l <= lmax; ++l)
        {
            for (int m = 0; m <= 2 * l; ++m)
            {
                const int index = table.get_lm_index(l, m);
                const double actual = table.Gaunt_Coefficients(index, index, 0);
                EXPECT_NEAR(actual, normalization, tolerance);
            }
        }
        if (lmax > 0)
        {
            const double expected = std::sqrt(5.0) / (5.0 * std::sqrt(ModuleBase::PI));
            const double coupled_d = table.Gaunt_Coefficients(1, 1, 4);
            const double forbidden_p = table.Gaunt_Coefficients(1, 1, 1);
            EXPECT_NEAR(coupled_d, expected, tolerance);
            EXPECT_DOUBLE_EQ(forbidden_p, 0.0);
        }
    }
}
