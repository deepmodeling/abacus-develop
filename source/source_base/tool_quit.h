#ifndef QUIT_H
#define QUIT_H

#include <cassert>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <valarray>
#include <vector>

namespace ModuleBase
{

//==========================================================
// GLOBAL FUNCTION :
// NAME : WARNING( write information into GlobalV::ofs_warning)
// NAME : QUIT( exit the running program)
// NAME : WARNING_QUIT( write information into
// 		  GlobalV::ofs_warning , and then quit)
//==========================================================
/**
 * @brief Print out warning information in warning.log file
 *
 * @param file The file where warning happens
 * @param description The warning information
 */
void WARNING(const std::string &file, const std::string &description);

/**
 * @brief Inject the global output directory used by QUIT/WARNING_QUIT/CHECK_WARNING_QUIT
 *        for log path resolution and user-facing messages.
 *
 * Caller-injected (typically once after input parameters are read).
 * If never set, paths fall back to CWD.
 */
void set_quit_out_dir(const std::string &dir);

/**
 * @brief Read back the injected global output directory.
 *        Returns an empty string if set_quit_out_dir was never called.
 */
const std::string &get_global_out_dir();

/**
 * @brief Inject the calculation tag used by CHECK_WARNING_QUIT to compose the
 *        fallback log filename ("running_<calculation>.log") when ofs_running
 *        is not already open.
 *
 * Caller-injected (typically once after input parameters are read).
 * If never set, the fallback filename uses an empty tag.
 */
void set_quit_calculation(const std::string &calculation);

//! Close the logs and exit successfully.
[[noreturn]] void QUIT(void);

/**
 * @brief Close the logs and exit. A nonzero status aborts an active MPI job.
 * @param ret Exit status.
 */
[[noreturn]] void QUIT(int ret);

/**
 * @brief Report a fatal error and call QUIT(1).
 *
 * @param file The file where warning happens
 * @param description The warning information
 */
[[noreturn]] void WARNING_QUIT(const std::string &file, const std::string &description);

/**
 * @brief Report a warning and call QUIT(ret).
 *
 * @param file The file where warning happens
 * @param description The warning information
 * @param ret Exit status.
 */
[[noreturn]] void WARNING_QUIT(const std::string &file, const std::string &description, int ret);

/**
 * @brief Report an error on the affected rank and terminate the job unless built with __NORMAL.
 *
 * @param error Whether this rank encountered an error.
 * @param file The file where warning happens
 * @param description The warning information
 */
void CHECK_WARNING_QUIT(const bool error, const std::string &file, const std::string &description);

} // namespace ModuleBase

#endif
