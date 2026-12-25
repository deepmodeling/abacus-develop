#include "source_estate/band_window.h"

#include <gtest/gtest.h>

#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace elecstate;

namespace
{

void append_record(std::vector<double>& records, const double occupation, const bool degenerate = false)
{
    records.push_back(occupation);
    records.push_back(degenerate ? 1.0 : 0.0);
}

std::pair<int, int> analyze_records(const std::vector<double>& records,
                                    const int nkstot,
                                    const int nspin,
                                    const bool converged,
                                    std::ostream& warnings,
                                    std::ostream& infos)
{
    return analyze_band_window(records, nkstot, nspin, converged, warnings, infos);
}

TEST(BandWindow, NonConvergedOccupiedBoundaryWarns)
{
    std::vector<double> records;
    append_record(records, 1.0, true);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 1, false, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("SCF did not converge"), std::string::npos);
    EXPECT_NE(warnings.str().find("normalized occupation=1.000000"), std::string::npos);
    EXPECT_NE(warnings.str().find("Increase NBANDS and repeat the calculation"), std::string::npos);
    EXPECT_EQ(warnings.str().find("+4"), std::string::npos);
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, ConvergedFullDegenerateBoundaryIsInfo)
{
    std::vector<double> records;
    append_record(records, 1.0, true);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 1, true, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 1);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_NE(infos.str().find("[BAND-WINDOW INFO]"), std::string::npos);
    EXPECT_NE(infos.str().find("verification calculation with more bands"), std::string::npos);
}

TEST(BandWindow, ConvergedPartialBoundaryWarns)
{
    std::vector<double> records;
    append_record(records, 0.5);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 1, true, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("normalized occupation=0.500000"), std::string::npos);
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, EmptyBoundaryIsSilentEvenWhenScfFails)
{
    std::vector<double> records;
    append_record(records, 0.0, true);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 1, false, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, QuietBoundariesAreSilentAfterConvergence)
{
    std::vector<double> records;
    append_record(records, 5.0e-4);
    append_record(records, 1.0);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 2, 1, true, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, FermiDiracTailBeyondFiveSigmaWarns)
{
    std::vector<double> records;
    append_record(records, 0.0066928509242848554);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 1, true, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("normalized occupation=0.006693"), std::string::npos);
}

TEST(BandWindow, SpinDownIndexUsesReducedSpinChannelCount)
{
    const int spin_kpoints = 2;
    std::vector<double> records(2 * spin_kpoints, 0.0);
    for (int ik = 0; ik < spin_kpoints; ++ik)
    {
        append_record(records, 1.0);
    }
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 2 * spin_kpoints, 2, false, warnings, infos);
    EXPECT_EQ(counts.first, spin_kpoints);
    EXPECT_NE(warnings.str().find("spin=2, k-point=1,"), std::string::npos);
    EXPECT_NE(warnings.str().find("spin=2, k-point=2,"), std::string::npos);
    EXPECT_EQ(warnings.str().find("spin=2, k-point=3,"), std::string::npos);
}

TEST(BandWindow, ReportOrderAndLimitUseGlobalKPointIndex)
{
    const int spin_kpoints = 4;
    const int nkstot = 2 * spin_kpoints;
    std::vector<double> records;
    for (int ik = 0; ik < nkstot; ++ik)
    {
        append_record(records, 1.0);
    }
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, nkstot, 2, false, warnings, infos);
    EXPECT_EQ(counts.first, nkstot);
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

} // namespace
