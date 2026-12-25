#include "source_estate/band_window.h"

#include <gtest/gtest.h>

#include <string>
#include <vector>

using namespace elecstate;

TEST(BandWindow, OccupiedBoundaryWarns)
{
    const std::string warning = analyze_band_window({1.0}, 1);
    EXPECT_NE(warning.find("normalized occupation=1.000000"), std::string::npos);
    EXPECT_NE(warning.find("Increase NBANDS and repeat the calculation"), std::string::npos);
    EXPECT_EQ(warning.find("+4"), std::string::npos);
}

TEST(BandWindow, PartialOccupationsWarn)
{
    const std::string warning = analyze_band_window({0.5, 0.0066928509242848554}, 1);
    EXPECT_NE(warning.find("normalized occupation=0.500000"), std::string::npos);
    EXPECT_NE(warning.find("normalized occupation=0.006693"), std::string::npos);
}

TEST(BandWindow, EmptyBoundaryIsSilent)
{
    const std::string warning = analyze_band_window({0.0, 1.0e-4}, 1);
    EXPECT_TRUE(warning.empty());
}

TEST(BandWindow, SpinDownIndexUsesReducedSpinChannelCount)
{
    std::vector<double> occupations(2, 0.0);
    occupations.insert(occupations.end(), 2, 1.0);
    const std::string warning = analyze_band_window(occupations, 2);
    EXPECT_NE(warning.find("spin=2, k-point=1,"), std::string::npos);
    EXPECT_NE(warning.find("spin=2, k-point=2,"), std::string::npos);
    EXPECT_EQ(warning.find("spin=2, k-point=3,"), std::string::npos);
}

TEST(BandWindow, ReportOrderAndLimitUseGlobalKPointIndex)
{
    const int spin_kpoints = 4;
    const std::vector<double> occupations(2 * spin_kpoints, 1.0);
    const std::string warning = analyze_band_window(occupations, 2);
    const std::size_t first = warning.find("spin=1, k-point=1,");
    const std::size_t second = warning.find("spin=1, k-point=2,");
    const std::size_t third = warning.find("spin=1, k-point=3,");
    const std::size_t fourth = warning.find("spin=1, k-point=4,");
    EXPECT_LT(first, second);
    EXPECT_LT(second, third);
    EXPECT_LT(third, fourth);
    EXPECT_NE(fourth, std::string::npos);
    EXPECT_EQ(warning.find("spin=2,"), std::string::npos);
    EXPECT_NE(warning.find("4 additional affected k-point(s) omitted"), std::string::npos);
}
