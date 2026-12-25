/**
 * @file band_window.h
 * @brief Post-SCF diagnostics for occupied states at the NBANDS boundary.
 *
 * Check the highest computed band for non-negligible occupation and report
 * occupied near-degenerate states that reach the band-window boundary.
 */
#ifndef ELECSTATE_BAND_WINDOW_H
#define ELECSTATE_BAND_WINDOW_H

#include "source_estate/elecstate.h"
#include "source_io/module_parameter/input_parameter.h"

#include <ostream>
#include <utility>
#include <vector>

namespace elecstate
{

/**
 * Analyze two values per global k point: the normalized highest-band occupation and a flag
 * for near-degeneracy of the highest two bands. Return warning and info counts.
 */
std::pair<int, int> analyze_band_window(const std::vector<double>& records,
                                        const int nkstot,
                                        const int nspin,
                                        const bool converged,
                                        std::ostream& warning_details,
                                        std::ostream& info_details);

/** Collect distributed band data and write diagnostics from the global root. */
void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log);

} // namespace elecstate

#endif // ELECSTATE_BAND_WINDOW_H
