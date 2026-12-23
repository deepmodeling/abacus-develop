#ifndef ELECSTATE_BAND_WINDOW_H
#define ELECSTATE_BAND_WINDOW_H

#include "source_estate/elecstate.h"
#include "source_io/module_parameter/input_parameter.h"

#include <ostream>
#include <utility>
#include <vector>

namespace elecstate
{

std::pair<int, int> analyze_band_window(const std::vector<double>& records,
                                        const int nkstot,
                                        const int nbands,
                                        const int nspin,
                                        const double smearing_sigma,
                                        const bool converged,
                                        const Efermi& efermi,
                                        std::ostream& warning_details,
                                        std::ostream& info_details);

void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log);

} // namespace elecstate

#endif // ELECSTATE_BAND_WINDOW_H
