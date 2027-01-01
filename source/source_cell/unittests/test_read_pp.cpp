#include "source_cell/atom_pseudo.h"
#include "source_cell/read_pp.h"

#include "gtest/gtest.h"

namespace
{
class AugmentationTest : public ::testing::Test
{
  protected:
    Pseudopot_upf reader;
    Atom_pseudo pp;

    void SetUp() override
    {
        pp.tvanp = true;
        pp.nbeta = 3;
        pp.lll = {0, 1, 2};
        pp.nqlc = 5;
        pp.r = {0.0, 0.25, 0.5, 0.75, 1.0};
        pp.mesh = 5;
        pp.kkbeta = 3;
        reader.qfunc.create(6, 5);
        for (int pair = 0; pair < 6; ++pair)
        {
            for (int ir = 0; ir < pp.mesh; ++ir)
            {
                reader.qfunc(pair, ir) = 10.0 * (pair + 1) + ir;
            }
        }
    }
};

TEST_F(AugmentationTest, PackedPairsAndParity)
{
    // Ordered as ss, sp, pp, sd, pd, dd. Each bit selects one multipole.
    const int allowed[] = {1, 2, 5, 4, 10, 21};
    reader.set_upf_q(pp);
    for (int pair = 0; pair < 6; ++pair)
    {
        for (int l = 0; l < pp.nqlc; ++l)
        {
            for (int ir = 0; ir < pp.mesh; ++ir)
            {
                const bool coupled = (allowed[pair] & (1 << l)) != 0;
                const double expected = coupled ? reader.qfunc(pair, ir) : 0.0;
                EXPECT_DOUBLE_EQ(pp.qfuncl(l, pair, ir), expected);
            }
        }
    }
}

TEST_F(AugmentationTest, InnerExpansionUsesStrictRadiusAndProjectorSupport)
{
    reader.nqf = 3;
    reader.rinner = {0.0, 0.5, 0.0, 1.25, 0.0};
    reader.qfcoef.create(3, 3, 5, 3);
    // Only the p-d pair has these polynomials. P1(t) = 2 - 3t + 4t^2.
    reader.qfcoef(1, 2, 1, 0) = 2.0;
    reader.qfcoef(1, 2, 1, 1) = -3.0;
    reader.qfcoef(1, 2, 1, 2) = 4.0;
    reader.qfcoef(1, 2, 3, 0) = -2.0;
    reader.set_upf_q(pp);

    EXPECT_DOUBLE_EQ(pp.qfuncl(1, 4, 0), 0.0);
    EXPECT_DOUBLE_EQ(pp.qfuncl(1, 4, 1), 0.028564453125);
    EXPECT_DOUBLE_EQ(pp.qfuncl(1, 4, 2), 52.0);
    EXPECT_DOUBLE_EQ(pp.qfuncl(3, 4, 2), -0.0625);
    EXPECT_DOUBLE_EQ(pp.qfuncl(3, 4, 3), 53.0);
    EXPECT_DOUBLE_EQ(pp.qfuncl(2, 2, 0), 30.0);
    EXPECT_DOUBLE_EQ(pp.qfuncl(2, 4, 1), 0.0);
}

TEST_F(AugmentationTest, NonmonotoneGridStopsAtFirstOuterPoint)
{
    pp.r = {0.0, 0.75, 0.25, 0.8, 1.0};
    pp.kkbeta = pp.mesh;
    reader.nqf = 1;
    reader.rinner = {0.5, 0.0, 0.0, 0.0, 0.0};
    reader.qfcoef.create(3, 3, 5, 1);
    reader.qfcoef(0, 0, 0, 0) = 2.0;
    reader.set_upf_q(pp);

    EXPECT_DOUBLE_EQ(pp.qfuncl(0, 0, 0), 0.0);
    // The later dip below the cutoff must not extend the polynomial region.
    for (int ir = 1; ir < pp.mesh; ++ir)
    {
        EXPECT_DOUBLE_EQ(pp.qfuncl(0, 0, ir), reader.qfunc(0, ir));
    }
}

TEST_F(AugmentationTest, LeavesResolvedAndNormConservingInputsAlone)
{
    pp.qfuncl.create(1, 1, 1);
    pp.qfuncl(0, 0, 0) = -7.0;
    reader.q_with_l = true;
    reader.set_upf_q(pp);
    EXPECT_DOUBLE_EQ(pp.qfuncl(0, 0, 0), -7.0);
    reader.q_with_l = false;
    pp.tvanp = false;
    reader.set_upf_q(pp);
    EXPECT_DOUBLE_EQ(pp.qfuncl(0, 0, 0), -7.0);
}
} // namespace
