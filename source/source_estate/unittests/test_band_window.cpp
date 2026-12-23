#include "source_estate/band_window.h"

#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace elecstate;

namespace
{

void append_record(std::vector<double>& records,
                   const int global_k,
                   const int spin,
                   const double weight,
                   const std::vector<double>& ekb,
                   const std::vector<double>& wg)
{
    records.push_back(global_k);
    records.push_back(weight);
    records.push_back(0.5);
    records.push_back(0.5);
    records.push_back(0.5);
    records.push_back(spin);
    records.insert(records.end(), ekb.begin(), ekb.end());
    records.insert(records.end(), wg.begin(), wg.end());
}

std::pair<int, int> analyze_records(const std::vector<double>& records,
                                    const int nkstot,
                                    const int nbands,
                                    const int nspin,
                                    const bool converged,
                                    const double smearing_sigma,
                                    const double fermi_energy,
                                    std::ostream& warning_details,
                                    std::ostream& info_details)
{
    Efermi efermi;
    efermi.ef = fermi_energy;
    return analyze_band_window(records,
                               nkstot,
                               nbands,
                               nspin,
                               smearing_sigma,
                               converged,
                               efermi,
                               warning_details,
                               info_details);
}

void make_al_like_spectrum(std::vector<double>& ekb, std::vector<double>& wg, const double weight)
{
    const double energies[6] = {11.1291135156, 11.1291745787, 11.1295753831,
                                11.1296620900, 11.1298585881, 11.1300560722};
    ekb.resize(30);
    wg.resize(30);
    for (int ib = 0; ib < 24; ++ib)
    {
        ekb[ib] = 0.1 * ib;
        wg[ib] = weight;
    }
    for (int ib = 24; ib < 30; ++ib)
    {
        ekb[ib] = energies[ib - 24] / ModuleBase::Ry_to_eV;
        wg[ib] = weight;
    }
}

TEST(BandWindow, NonConvergedOccupiedBoundaryWarns)
{
    const double weight = 1.0 / 64.0;
    std::vector<double> ekb;
    std::vector<double> wg;
    make_al_like_spectrum(ekb, wg, weight);
    std::vector<double> records;
    append_record(records, 0, 0, weight, ekb, wg);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 30, 1, false, 0.0074,
                                                       12.0562144543 / ModuleBase::Ry_to_eV, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("Boundary group: bands 25-30"), std::string::npos);
    EXPECT_NE(warnings.str().find("Highest computed band: 30"), std::string::npos);
    EXPECT_NE(warnings.str().find("Normalized occupation: 1.000000"), std::string::npos);
    EXPECT_EQ(warnings.str().find("The highest computed band is partially occupied."), std::string::npos);
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, ConvergedFullDegenerateBoundaryIsInfo)
{
    const double weight = 1.0 / 64.0;
    std::vector<double> ekb;
    std::vector<double> wg;
    make_al_like_spectrum(ekb, wg, weight);
    std::vector<double> records;
    append_record(records, 0, 0, weight, ekb, wg);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 30, 1, true, 0.0074,
                                                       12.0562144543 / ModuleBase::Ry_to_eV, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 1);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_NE(infos.str().find("[BAND-WINDOW INFO]"), std::string::npos);
    EXPECT_NE(infos.str().find("verification calculation with more bands"), std::string::npos);
}

TEST(BandWindow, ConvergedPartialBoundaryWarns)
{
    const double weight = 0.125;
    std::vector<double> records;
    append_record(records, 0, 0, weight, {0.1, 0.2, 0.3, 0.4}, {weight, weight, weight, 0.5 * weight});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 4, 1, true, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("The highest computed band is partially occupied."), std::string::npos);
    EXPECT_NE(warnings.str().find("Normalized occupation: 0.500000"), std::string::npos);
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, EmptyBoundaryIsSilentEvenWhenScfFails)
{
    const double weight = 1.0 / 810.0;
    std::vector<double> ekb(59);
    std::vector<double> wg(59, weight);
    for (int ib = 0; ib < 59; ++ib)
    {
        ekb[ib] = 0.01 * ib;
    }
    wg[58] = 0.0;
    std::vector<double> records;
    append_record(records, 0, 0, weight, ekb, wg);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 59, 2, false, 7.35e-5, 0.95, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, WeakSmearingTailIsSilentAfterConvergence)
{
    const double weight = 0.25;
    std::vector<double> records;
    append_record(records, 0, 0, weight, {0.1, 0.9}, {weight, weight * 5.0e-4});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 2, 1, true, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
}

TEST(BandWindow, FullNondegenerateBoundaryIsSilentAfterConvergence)
{
    const double weight = 0.25;
    std::vector<double> records;
    append_record(records, 0, 0, weight, {0.1, 0.9}, {weight, weight});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 2, 1, true, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
}

TEST(BandWindow, SpinPolarizedOccupationUsesOneElectronFullScale)
{
    const double weight = 0.125;
    std::vector<double> records;
    append_record(records, 0, 0, weight, {0.1, 0.9}, {weight, 0.5 * weight});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 2, 2, true, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("Normalized occupation: 0.500000"), std::string::npos);
}

TEST(BandWindow, ZeroWeightKPointIsSilent)
{
    std::vector<double> records;
    append_record(records, 0, 0, 0.0, {0.1, 0.9}, {0.0, 0.0});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 2, 1, false, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 0);
    EXPECT_EQ(counts.second, 0);
    EXPECT_TRUE(warnings.str().empty());
    EXPECT_TRUE(infos.str().empty());
}

TEST(BandWindow, FermiDiracTailBeyondFiveSigmaWarns)
{
    const double weight = 0.25;
    const double fd_occupation = 0.0066928509242848554;
    std::vector<double> records;
    append_record(records, 0, 0, weight, {0.9, 1.1}, {weight, weight * fd_occupation});
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 2, 1, true, 0.02, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("The highest computed band is partially occupied."), std::string::npos);
    EXPECT_NE(warnings.str().find("Normalized occupation: 0.006693"), std::string::npos);
}

TEST(BandWindow, SpinDownIndexUsesReducedSpinChannelCount)
{
    const int spin_kpoints = 10;
    const int nkstot = 2 * spin_kpoints;
    std::vector<double> records;
    for (int ik = 0; ik < nkstot; ++ik)
    {
        const int spin = ik / spin_kpoints;
        const double top_occupation = spin == 1 ? 0.125 : 0.0;
        append_record(records, ik, spin, 0.125, {0.1, 0.9}, {0.125, top_occupation});
    }
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, nkstot, 2, 2, false, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, spin_kpoints);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("spin=2, k-point=1,"), std::string::npos);
    EXPECT_NE(warnings.str().find("spin=2, k-point=4,"), std::string::npos);
    EXPECT_EQ(warnings.str().find("spin=2, k-point=11,"), std::string::npos);
}

TEST(BandWindow, ReportsFollowGlobalKPointOrder)
{
    const int spin_kpoints = 4;
    const int nkstot = 2 * spin_kpoints;
    const int pool_order[nkstot] = {0, 4, 1, 5, 2, 6, 3, 7};
    std::vector<double> records;
    for (int order = 0; order < nkstot; ++order)
    {
        const int global_k = pool_order[order];
        const int spin = global_k / spin_kpoints;
        append_record(records, global_k, spin, 0.125, {0.1, 0.9}, {0.125, 0.125});
    }
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, nkstot, 2, 2, false, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, nkstot);
    EXPECT_EQ(counts.second, 0);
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
    EXPECT_NE(output.find("4 additional affected k-point(s)"), std::string::npos);
}

TEST(BandWindow, ReportLimitsDetailedKPointList)
{
    std::vector<double> records;
    for (int ik = 0; ik < 6; ++ik)
    {
        append_record(records, ik, 0, 0.25, {0.1, 0.9}, {0.25, 0.25});
    }
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 6, 2, 1, false, 0.0074, 1.0, warnings, infos);
    EXPECT_EQ(counts.first, 6);
    EXPECT_EQ(counts.second, 0);
    EXPECT_NE(warnings.str().find("2 additional affected k-point(s)"), std::string::npos);
}

TEST(BandWindow, SuggestionsAvoidNumericBandCounts)
{
    const double weight = 1.0 / 64.0;
    std::vector<double> ekb;
    std::vector<double> wg;
    make_al_like_spectrum(ekb, wg, weight);
    std::vector<double> records;
    append_record(records, 0, 0, weight, ekb, wg);
    std::ostringstream warnings;
    std::ostringstream infos;

    const std::pair<int, int> counts = analyze_records(records, 1, 30, 1, false, 0.0074,
                                                       12.0562144543 / ModuleBase::Ry_to_eV, warnings, infos);
    EXPECT_EQ(counts.first, 1);
    EXPECT_EQ(counts.second, 0);
    EXPECT_EQ(warnings.str().find("at least"), std::string::npos);
    EXPECT_EQ(warnings.str().find("required"), std::string::npos);
    EXPECT_EQ(warnings.str().find("trial"), std::string::npos);
    EXPECT_EQ(warnings.str().find("+4"), std::string::npos);
    EXPECT_NE(warnings.str().find("Increase NBANDS and repeat the calculation"), std::string::npos);
}

} // namespace
