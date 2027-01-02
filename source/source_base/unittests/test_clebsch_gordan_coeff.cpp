#include "source_base/clebsch_gordan_coeff.h"
#include "source_base/matrix.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/vector3.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <cmath>
#include <string>

TEST(ClebschGordanTest, ClebschGordanExit)
{
    const int channels = -1;
    ModuleBase::realArray ap;
    ModuleBase::IntArray lpx;
    ModuleBase::IntArray lpl;

    std::string output;
    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleBase::Clebsch_Gordan::clebsch_gordan(channels, ap, lpx, lpl), ::testing::ExitedWithCode(1), "");
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("Clebsch_Gordan: lmaxkb + 1 < 0"));
}

TEST(ClebschGordanTest, ClebschGordan)
{
    const int channels = 2;
    ModuleBase::realArray ap;
    ModuleBase::IntArray lpx;
    ModuleBase::IntArray lpl;

    ModuleBase::Clebsch_Gordan::clebsch_gordan(channels, ap, lpx, lpl);
    EXPECT_NEAR(ap(0, 0, 0), 0.28209479177387564, 1.0e-14);
    EXPECT_EQ(lpx(0, 0), 1);
    EXPECT_EQ(lpx(3, 3), 3);
    EXPECT_EQ(lpl(0, 0, 5), 0);
    EXPECT_EQ(lpl(3, 3, 8), 0);
}

TEST(ClebschGordanTest, ConstantAndAxialProducts)
{
    ModuleBase::realArray ap;
    ModuleBase::IntArray counts;
    ModuleBase::IntArray indices;
    ModuleBase::Clebsch_Gordan::clebsch_gordan(1, ap, counts, indices);
    EXPECT_NEAR(ap(0, 0, 0), 0.28209479177387814, 1e-15);
    EXPECT_EQ(counts(0, 0), 1);
    EXPECT_EQ(indices(0, 0, 0), 0);

    // Y10^2 = Y00 / sqrt(4 pi) + Y20 / sqrt(5 pi).
    ModuleBase::Clebsch_Gordan::clebsch_gordan(2, ap, counts, indices);
    ASSERT_EQ(counts(1, 1), 2);
    EXPECT_EQ(indices(1, 1, 0), 0);
    EXPECT_EQ(indices(1, 1, 1), 4);
    EXPECT_NEAR(ap(0, 1, 1), 0.28209479177387814, 1e-15);
    EXPECT_NEAR(ap(4, 1, 1), 0.252313252202016, 1e-15);
}

TEST(ClebschGordanTest, ReconstructsAllProductsThroughF)
{
    ModuleBase::realArray ap;
    ModuleBase::IntArray counts;
    ModuleBase::IntArray indices;
    ModuleBase::Clebsch_Gordan::clebsch_gordan(4, ap, counts, indices);
    // Directions independent of the quadrature, including the pole.
    const ModuleBase::Vector3<double> directions[] = {{1, -2, 3}, {-3, 5, 2}, {0, 0, 1}};
    ModuleBase::matrix y(49, 3);
    ModuleBase::YlmReal::Ylm_Real(49, 3, directions, y);
    for (int i = 0; i < 16; ++i)
    {
        for (int j = 0; j < 16; ++j)
        {
            int count = 0;
            double product[3] = {};
            for (int k = 0; k < 49; ++k)
            {
                const double coefficient = ap(k, i, j);
                EXPECT_DOUBLE_EQ(coefficient, ap(k, j, i));
                if (std::abs(coefficient) > 1e-3)
                {
                    ASSERT_LT(count, counts(i, j));
                    EXPECT_EQ(indices(i, j, count), k);
                    ++count;
                }
                for (int p = 0; p < 3; ++p)
                {
                    product[p] += coefficient * y(k, p);
                }
            }
            EXPECT_EQ(count, counts(i, j));
            for (int p = 0; p < 3; ++p)
            {
                const double expected = y(i, p) * y(j, p);
                EXPECT_NEAR(product[p], expected, 1e-13);
            }
        }
    }
}
