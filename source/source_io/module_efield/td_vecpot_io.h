#ifndef TD_VECPOT_IO_H
#define TD_VECPOT_IO_H

#include "source_base/vector3.h"

#include <fstream>
#include <string>
#include <vector>

namespace ModuleIO
{

/**
 * @brief Read Cartesian vector potentials for an RT-TDDFT calculation.
 *
 * @param input_dir Input directory including its trailing path separator.
 * @return Vector potentials in atomic units, ordered by file row.
 */
std::vector<ModuleBase::Vector3<double>> read_td_vecpot(const std::string &input_dir);

/** @brief Reject output that aliases the input file, including symbolic and hard links. */
void check_td_vecpot_paths(const std::string &input_dir, const std::string &output_dir);

/**
 * @brief Prepare the vector-potential output file for an RT-TDDFT calculation.
 *
 * @param output_dir Output directory including its trailing path separator.
 * @param restart Whether the calculation continues from an MD/RT-TDDFT restart.
 * @param log Running log for notices when the output file is created.
 */
void prep_td_vecpot_out(const std::string &output_dir, bool restart, std::ofstream *log);

/**
 * @brief Append one Cartesian vector-potential sample.
 *
 * @param output_dir Output directory including its trailing path separator.
 * @param electronic_step Zero-based electronic-step index.
 * @param vector_pot Cartesian vector potential in atomic units.
 */
void write_td_vecpot(const std::string &output_dir, int electronic_step, const ModuleBase::Vector3<double> &vector_pot);

} // namespace ModuleIO

#endif
