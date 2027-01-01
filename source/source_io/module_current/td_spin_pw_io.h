#ifndef TD_SPIN_PW_IO_H
#define TD_SPIN_PW_IO_H
#include "source_pw/module_rt/td_obs_pw.h"

#include <array>
#include <fstream>
#include <string>
#include <vector>

namespace ModuleIO
{
/**
 * @brief Write globally reduced endpoint data on the designated output rank only.
 * @param totstep Zero-based global electronic step, written as totstep + 1.
 * @param time_fs Physical time in fs, written with six decimal places; the initial state is at zero.
 */
void write_td_mag(
    const std::string &directory,
    int totstep,
    double time_fs,
    const std::vector<std::string> &orbitals,
    const std::string &mag_partition,
    const std::string &orbital_dir,
    double onsite_radius,
    const pw::TDSpinResultPW &spin,
    std::ofstream *log);

//! Write total and atom-resolved spin torques.
void write_td_torque(
    const std::string &directory,
    int totstep,
    double time_fs,
    const pw::TDSpinResultPW &spin,
    std::ofstream *log);

//! Write the spin-current tensor in flow-major order.
void write_spin_cur(
    const std::string &directory,
    int totstep,
    double time_fs,
    const std::array<double, 9> &spin,
    std::ofstream *log);
} // namespace ModuleIO
#endif
