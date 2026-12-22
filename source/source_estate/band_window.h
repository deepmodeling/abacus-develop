#ifndef ELECSTATE_BAND_WINDOW_H
#define ELECSTATE_BAND_WINDOW_H

#include "source_base/matrix.h"
#include "source_estate/elecstate.h"
#include "source_io/module_parameter/input_parameter.h"

#include <array>
#include <ostream>
#include <string>
#include <vector>

namespace elecstate
{

struct BandWindowKPoint
{
    int spin = 0;
    int index = 0;
    double weight = 0.0;
    double fermi_energy = 0.0;
    std::array<double, 3> direct = {{0.0, 0.0, 0.0}};
};

struct BandWindowConfig
{
    bool converged = false;
    int nspin = 1;
    double smearing_sigma = 0.0;
    double empty_occupation_tolerance = 1.0e-4;
    double partial_occupation_threshold = 1.0e-3;
    double full_occupation_threshold = 0.99;
    int max_reported_kpoints = 4;
};

struct BandWindowFinding
{
    int spin = 0;
    int kpoint = 0;
    std::array<double, 3> direct = {{0.0, 0.0, 0.0}};
    int highest_band = 0;
    int first_band_in_group = 0;
    double energy = 0.0;
    double fermi_energy = 0.0;
    double weighted_occupation = 0.0;
    double normalized_occupation = 0.0;
    bool partial = false;
};

struct BandWindowReport
{
    std::vector<BandWindowFinding> warnings;
    std::vector<BandWindowFinding> infos;
};

BandWindowReport analyze_band_window(const ModuleBase::matrix& ekb,
                                     const ModuleBase::matrix& wg,
                                     const std::vector<BandWindowKPoint>& kpoints,
                                     const BandWindowConfig& config);

std::string format_band_window_summary(const BandWindowReport& report);

std::string format_band_window_details(const BandWindowReport& report,
                                       const bool converged,
                                       const int max_reported_kpoints);

void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log);

} // namespace elecstate

#endif // ELECSTATE_BAND_WINDOW_H
