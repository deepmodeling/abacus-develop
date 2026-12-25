/**
 * @file band_window.h
 * @brief Warn when the highest computed band is not nearly empty after SCF.
 *
 * With smearing, the top of the band window should provide nearly empty states.
 * A highest band with non-negligible occupation suggests checking NBANDS.
 */
#ifndef ELECSTATE_BAND_WINDOW_H
#define ELECSTATE_BAND_WINDOW_H

#include "source_estate/elecstate.h"
#include "source_io/module_parameter/input_parameter.h"

#include <ostream>
#include <vector>

namespace elecstate
{

/** Report the number of k points whose highest-band occupation exceeds 1e-4. */
int analyze_band_window(const std::vector<double>& occupations,
                        const int nkstot,
                        const int nspin,
                        std::ostream& warning_details);

/** Collect distributed occupations and write diagnostics from the global root. */
void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log);

} // namespace elecstate

#endif // ELECSTATE_BAND_WINDOW_H
