#ifndef TD_EFIELD_IO_H
#define TD_EFIELD_IO_H

#include "source_estate/module_pot/td_field_manager.h"

#include <fstream>
#include <string>

namespace ModuleIO
{

/**
 * @brief Initialize total electric-field and analytic electric-field or dipole-moment output files.
 * Fresh calculations truncate the files; restarts preserve existing samples.
 *
 * @param output_dir Output directory including its trailing path separator.
 * @param manager Electric-field source and configured analytic fields.
 * @param restart Whether the calculation continues from an MD/RT-TDDFT restart.
 * @param log Running log for notices when output files are created.
 */
void init_efield_out(
    const std::string &output_dir,
    const elecstate::TDFieldManager &manager,
    const bool &restart,
    std::ofstream *log);

/**
 * @brief Append the current electric-field or dipole-moment samples to their output files.
 * Times are written in fs with six decimal places, starting at physical time zero.
 * Field components use scientific notation with twelve decimal places; columns are right-aligned.
 *
 * @param manager Time-dependent electric-field state for the current electronic step.
 * @param output_dir Output directory including its trailing path separator.
 */
void append_efield(const elecstate::TDFieldManager &manager, const std::string &output_dir);

} // namespace ModuleIO

#endif
