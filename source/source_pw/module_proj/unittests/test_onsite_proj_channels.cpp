#include "source_pw/module_proj/onsite_proj_channels.h"

#include "gtest/gtest.h"
#include <vector>

TEST(OnsiteProjChannels, SingleZetaHydrogenWithEitherOrbitalHeader)
{
    // Both H 1s files contain just one radial. The 6au file includes p in Lmax with zero zetas.
    const std::vector<int> hydrogen_8au = {1};
    const std::vector<int> hydrogen_6au = {1, 0};
    EXPECT_EQ(1, projectors::onsite_shell_count(hydrogen_8au, 0, "H_gga_8au_100Ry_1s.orb"));
    EXPECT_EQ(1, projectors::onsite_shell_count(hydrogen_6au, 0, "H_gga_6au_60Ry_1s.orb"));
    EXPECT_EQ(1, projectors::onsite_shell_count(hydrogen_8au, -1, "H_gga_8au_100Ry_1s.orb"));
}

TEST(OnsiteProjChannels, IncludesRequestedHighestShellWithoutAdditionalZetas)
{
    const std::vector<int> nzeta = {2, 1, 1};
    EXPECT_EQ(3, projectors::onsite_shell_count(nzeta, 2, "Fe_gga_6au_100Ry_2s1p1d.orb"));
}

TEST(OnsiteProjChannels, PreservesIronLayoutWithHigherPolarizationShell)
{
    const std::vector<int> nzeta = {4, 2, 2, 1};
    EXPECT_EQ(3, projectors::onsite_shell_count(nzeta, 2, "Fe_gga_6au_100Ry_4s2p2d1f.orb"));
    EXPECT_EQ(3, projectors::onsite_shell_count(nzeta, -1, "Fe_gga_6au_100Ry_4s2p2d1f.orb"));
}

TEST(OnsiteProjChannels, RejectsRequestedShellWithoutARadial)
{
    const std::vector<int> nzeta = {1, 0};
    EXPECT_EXIT(projectors::onsite_shell_count(nzeta, 1, "H.orb"), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(projectors::onsite_shell_count(nzeta, 2, "H.orb"), ::testing::ExitedWithCode(1), "");
}

TEST(OnsiteProjChannels, RejectsGapBeforeCorrelatedShell)
{
    const std::vector<int> nzeta = {1, 0, 1};
    EXPECT_EXIT(projectors::onsite_shell_count(nzeta, 2, "gapped.orb"), ::testing::ExitedWithCode(1), "");
}
