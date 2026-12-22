#include "source_estate/band_window.h"

#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <string>
#include <vector>

using namespace elecstate;

namespace
{

BandWindowKPoint make_kpoint(const double weight, const double fermi_energy)
{
    BandWindowKPoint kpoint;
    kpoint.spin = 0;
    kpoint.index = 10;
    kpoint.weight = weight;
    kpoint.fermi_energy = fermi_energy;
    kpoint.direct = {{0.5, 0.5, 0.5}};
    return kpoint;
}

void make_al_like_spectrum(ModuleBase::matrix& ekb, ModuleBase::matrix& wg, const double weight)
{
    const double energies[6] = {11.1291135156, 11.1291745787, 11.1295753831,
                                11.1296620900, 11.1298585881, 11.1300560722};
    ekb.create(1, 30);
    wg.create(1, 30);
    for (int ib = 0; ib < 24; ++ib)
    {
        ekb(0, ib) = 0.1 * ib;
        wg(0, ib) = weight;
    }
    for (int ib = 24; ib < 30; ++ib)
    {
        ekb(0, ib) = energies[ib - 24] / ModuleBase::Ry_to_eV;
        wg(0, ib) = weight;
    }
}

TEST(BandWindow, NonConvergedOccupiedBoundaryWarns)
{
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    const double weight = 1.0 / 64.0;
    make_al_like_spectrum(ekb, wg, weight);
    BandWindowConfig config;
    config.converged = false;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 12.0562144543 / ModuleBase::Ry_to_eV)}, config);
    ASSERT_EQ(report.warnings.size(), 1);
    EXPECT_TRUE(report.infos.empty());
    EXPECT_EQ(report.warnings[0].first_band_in_group, 25);
    EXPECT_EQ(report.warnings[0].highest_band, 30);
    EXPECT_DOUBLE_EQ(report.warnings[0].normalized_occupation, 1.0);
    EXPECT_FALSE(report.warnings[0].partial);
}

TEST(BandWindow, ConvergedFullDegenerateBoundaryIsInfo)
{
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    const double weight = 1.0 / 64.0;
    make_al_like_spectrum(ekb, wg, weight);
    BandWindowConfig config;
    config.converged = true;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 12.0562144543 / ModuleBase::Ry_to_eV)}, config);
    ASSERT_EQ(report.infos.size(), 1);
    EXPECT_TRUE(report.warnings.empty());
    const std::string details = format_band_window_details(report, config.converged, config.max_reported_kpoints);
    EXPECT_NE(details.find("[BAND-WINDOW INFO]"), std::string::npos);
    EXPECT_NE(details.find("verification calculation with more bands"), std::string::npos);
    EXPECT_EQ(details.find("[BAND-WINDOW WARNING]"), std::string::npos);
}

TEST(BandWindow, ConvergedPartialBoundaryWarns)
{
    ModuleBase::matrix ekb(1, 4);
    ModuleBase::matrix wg(1, 4);
    const double weight = 0.125;
    for (int ib = 0; ib < 4; ++ib)
    {
        ekb(0, ib) = 0.1 * ib;
        wg(0, ib) = weight;
    }
    wg(0, 3) = 0.5 * weight;
    BandWindowConfig config;
    config.converged = true;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 1.0)}, config);
    ASSERT_EQ(report.warnings.size(), 1);
    EXPECT_TRUE(report.warnings[0].partial);
    EXPECT_DOUBLE_EQ(report.warnings[0].normalized_occupation, 0.5);
    EXPECT_TRUE(report.infos.empty());
}

TEST(BandWindow, EmptyBoundaryIsSilentEvenWhenScfFails)
{
    ModuleBase::matrix ekb(1, 59);
    ModuleBase::matrix wg(1, 59);
    const double weight = 1.0 / 810.0;
    for (int ib = 0; ib < 59; ++ib)
    {
        ekb(0, ib) = 0.01 * ib;
        wg(0, ib) = weight;
    }
    wg(0, 58) = 0.0;
    BandWindowConfig config;
    config.converged = false;
    config.nspin = 2;
    config.smearing_sigma = 7.35e-5;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 0.95)}, config);
    EXPECT_TRUE(report.warnings.empty());
    EXPECT_TRUE(report.infos.empty());
}

TEST(BandWindow, WeakSmearingTailIsSilentAfterConvergence)
{
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    const double weight = 0.25;
    ekb(0, 0) = 0.1;
    ekb(0, 1) = 0.9;
    wg(0, 0) = weight;
    wg(0, 1) = weight * 5.0e-4;
    BandWindowConfig config;
    config.converged = true;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 1.0)}, config);
    EXPECT_TRUE(report.warnings.empty());
    EXPECT_TRUE(report.infos.empty());
}

TEST(BandWindow, FullNondegenerateBoundaryIsSilentAfterConvergence)
{
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    const double weight = 0.25;
    ekb(0, 0) = 0.1;
    ekb(0, 1) = 0.9;
    wg(0, 0) = weight;
    wg(0, 1) = weight;
    BandWindowConfig config;
    config.converged = true;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 1.0)}, config);
    EXPECT_TRUE(report.warnings.empty());
    EXPECT_TRUE(report.infos.empty());
}

TEST(BandWindow, SpinPolarizedOccupationUsesOneElectronFullScale)
{
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    const double weight = 0.125;
    ekb(0, 0) = 0.1;
    ekb(0, 1) = 0.9;
    wg(0, 0) = weight;
    wg(0, 1) = 0.5 * weight;
    BandWindowConfig config;
    config.converged = true;
    config.nspin = 2;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 1.0)}, config);
    ASSERT_EQ(report.warnings.size(), 1);
    EXPECT_DOUBLE_EQ(report.warnings[0].normalized_occupation, 0.5);
}

TEST(BandWindow, ZeroWeightKPointIsSilent)
{
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    ekb(0, 0) = 0.1;
    ekb(0, 1) = 0.9;
    wg(0, 0) = 0.0;
    wg(0, 1) = 0.0;
    BandWindowConfig config;
    config.converged = false;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(0.0, 1.0)}, config);
    EXPECT_TRUE(report.warnings.empty());
    EXPECT_TRUE(report.infos.empty());
}

TEST(BandWindow, FermiDiracTailBeyondFiveSigmaWarns)
{
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    const double weight = 0.25;
    const double fd_occupation = 0.0066928509242848554;
    ekb(0, 0) = 0.9;
    ekb(0, 1) = 1.1;
    wg(0, 0) = weight;
    wg(0, 1) = weight * fd_occupation;
    BandWindowConfig config;
    config.converged = true;
    config.smearing_sigma = 0.02;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 1.0)}, config);
    ASSERT_EQ(report.warnings.size(), 1);
    EXPECT_TRUE(report.warnings[0].partial);
    EXPECT_DOUBLE_EQ(report.warnings[0].normalized_occupation, fd_occupation);
}

TEST(BandWindow, SpinDownIndexUsesReducedSpinChannelCount)
{
    const int spin_kpoints = 10;
    const int nkstot = 2 * spin_kpoints;
    ModuleBase::matrix ekb(nkstot, 2);
    ModuleBase::matrix wg(nkstot, 2);
    std::vector<BandWindowKPoint> kpoints;
    kpoints.reserve(nkstot);
    for (int ik = 0; ik < nkstot; ++ik)
    {
        ekb(ik, 0) = 0.1;
        ekb(ik, 1) = 0.9;
        wg(ik, 0) = 0.125;
        wg(ik, 1) = 0.125;
        BandWindowKPoint kpoint = make_kpoint(0.125, 1.0);
        kpoint.index = ik + 1;
        kpoint.spin = ik / spin_kpoints;
        kpoints.push_back(kpoint);
    }
    BandWindowConfig config;
    config.converged = false;
    config.nspin = 2;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, kpoints, config);
    ASSERT_EQ(report.warnings.size(), nkstot);
    EXPECT_EQ(report.warnings[10].kpoint, 1);
    EXPECT_EQ(report.warnings[15].kpoint, 6);
    EXPECT_EQ(report.warnings[19].kpoint, 10);
}

TEST(BandWindow, ReportLimitsDetailedKPointList)
{
    ModuleBase::matrix ekb(6, 2);
    ModuleBase::matrix wg(6, 2);
    std::vector<BandWindowKPoint> kpoints;
    for (int ik = 0; ik < 6; ++ik)
    {
        ekb(ik, 0) = 0.1;
        ekb(ik, 1) = 0.9;
        wg(ik, 0) = 0.25;
        wg(ik, 1) = 0.25;
        kpoints.push_back(make_kpoint(0.25, 1.0));
    }
    BandWindowConfig config;
    config.converged = false;
    config.smearing_sigma = 0.0074;
    config.max_reported_kpoints = 2;

    const BandWindowReport report = analyze_band_window(ekb, wg, kpoints, config);
    ASSERT_EQ(report.warnings.size(), 6);
    const std::string details = format_band_window_details(report, config.converged, config.max_reported_kpoints);
    EXPECT_NE(details.find("4 additional affected k-point(s)"), std::string::npos);
}

TEST(BandWindow, SuggestionsAvoidNumericBandCounts)
{
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    const double weight = 1.0 / 64.0;
    make_al_like_spectrum(ekb, wg, weight);
    BandWindowConfig config;
    config.converged = false;
    config.smearing_sigma = 0.0074;

    const BandWindowReport report = analyze_band_window(ekb, wg, {make_kpoint(weight, 12.0562144543 / ModuleBase::Ry_to_eV)}, config);
    const std::string summary = format_band_window_summary(report);
    const std::string details = format_band_window_details(report, config.converged, config.max_reported_kpoints);
    EXPECT_EQ(summary.find("at least"), std::string::npos);
    EXPECT_EQ(details.find("at least"), std::string::npos);
    EXPECT_EQ(details.find("required"), std::string::npos);
    EXPECT_EQ(details.find("trial"), std::string::npos);
    EXPECT_EQ(details.find("+4"), std::string::npos);
    EXPECT_NE(details.find("Increase NBANDS and repeat the calculation"), std::string::npos);
}

} // namespace
