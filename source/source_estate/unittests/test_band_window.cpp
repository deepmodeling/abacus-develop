#include "source_estate/band_window.h"

#include <gtest/gtest.h>

#include <sstream>
#include <string>
#include <vector>

using namespace elecstate;

TEST(BandWindow, OccupiedBoundaryWarns)
{
    const std::vector<double> occupations = {1.0};
    std::ostringstream warnings;

    const int count = analyze_band_window(occupations, 1, 1, warnings);
    EXPECT_EQ(count, 1);
    EXPECT_NE(warnings.str().find("normalized occupation=1.000000"), std::string::npos);
    EXPECT_NE(warnings.str().find("Increase NBANDS and repeat the calculation"), std::string::npos);
    EXPECT_EQ(warnings.str().find("+4"), std::string::npos);
}

TEST(BandWindow, PartialOccupationsWarn)
{
    const std::vector<double> occupations = {0.5, 0.0066928509242848554};
    std::ostringstream warnings;

    const int count = analyze_band_window(occupations, 2, 1, warnings);
    EXPECT_EQ(count, 2);
    EXPECT_NE(warnings.str().find("normalized occupation=0.500000"), std::string::npos);
    EXPECT_NE(warnings.str().find("normalized occupation=0.006693"), std::string::npos);
}

TEST(BandWindow, EmptyBoundaryIsSilent)
{
    const std::vector<double> occupations = {0.0, 1.0e-4};
    std::ostringstream warnings;

    const int count = analyze_band_window(occupations, 2, 1, warnings);
    EXPECT_EQ(count, 0);
    EXPECT_TRUE(warnings.str().empty());
}

TEST(BandWindow, SpinDownIndexUsesReducedSpinChannelCount)
{
    const int spin_kpoints = 2;
    std::vector<double> occupations(spin_kpoints, 0.0);
    occupations.insert(occupations.end(), spin_kpoints, 1.0);
    std::ostringstream warnings;

    const int count = analyze_band_window(occupations, 2 * spin_kpoints, 2, warnings);
    EXPECT_EQ(count, spin_kpoints);
    EXPECT_NE(warnings.str().find("spin=2, k-point=1,"), std::string::npos);
    EXPECT_NE(warnings.str().find("spin=2, k-point=2,"), std::string::npos);
    EXPECT_EQ(warnings.str().find("spin=2, k-point=3,"), std::string::npos);
}

TEST(BandWindow, ReportOrderAndLimitUseGlobalKPointIndex)
{
    const int spin_kpoints = 4;
    const int nkstot = 2 * spin_kpoints;
    const std::vector<double> occupations(nkstot, 1.0);
    std::ostringstream warnings;

    const int count = analyze_band_window(occupations, nkstot, 2, warnings);
    EXPECT_EQ(count, nkstot);
    const std::string output = warnings.str();
    const std::size_t first = output.find("spin=1, k-point=1,");
    const std::size_t second = output.find("spin=1, k-point=2,");
    const std::size_t third = output.find("spin=1, k-point=3,");
    const std::size_t fourth = output.find("spin=1, k-point=4,");
    EXPECT_LT(first, second);
    EXPECT_LT(second, third);
    EXPECT_LT(third, fourth);
    EXPECT_NE(fourth, std::string::npos);
    EXPECT_EQ(output.find("spin=2,"), std::string::npos);
    EXPECT_NE(output.find("4 additional affected k-point(s) omitted"), std::string::npos);
}
