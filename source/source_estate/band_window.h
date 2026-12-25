/**
 * @file band_window.h
 * @brief Post-SCF diagnostics for occupied states at the NBANDS boundary.
 *
 * These functions check the highest computed band for non-negligible occupation
 * and identify occupied near-degenerate groups that reach the band-window boundary.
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
 * Analyze global-k records and return the warning and info counts.
 * Each record contains six metadata values, followed by NBANDS eigenvalues
 * and NBANDS weighted occupations. Detailed diagnostics are appended to the
 * corresponding output streams.
 */
std::pair<int, int> analyze_band_window(const std::vector<double>& records,
                                        const int nkstot,
                                        const int nbands,
                                        const int nspin,
                                        const double smearing_sigma,
                                        const bool converged,
                                        const Efermi& efermi,
                                        std::ostream& warning_details,
                                        std::ostream& info_details);

/**
 * Collect distributed band data, evaluate the diagnostic on every rank, and
 * write warnings and informational messages from the global root rank.
 */
void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log);

} // namespace elecstate

#endif // ELECSTATE_BAND_WINDOW_H
