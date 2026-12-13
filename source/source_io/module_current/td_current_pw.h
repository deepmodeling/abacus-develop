#ifndef TD_CURRENT_PW_H
#define TD_CURRENT_PW_H

#include "source_pw/module_rt/td_obs_pw.h"

#include <fstream>
#include <string>

namespace ModuleIO
{
//! Write reduced charge currents on the output rank; performs no collectives.
void write_current_pw(
    const pw::TDCurrentResult &current,
    int totstep,
    int nk_per_spin,
    bool out_current_k,
    const std::string &out_dir,
    std::ofstream *log);

//! Write ionic and combined transport currents at the same accepted electronic endpoint.
void write_ion_current_pw(
    const pw::TDCurrentResult &current,
    const int &totstep,
    const std::string &out_dir,
    std::ofstream *log);
} // namespace ModuleIO
#endif
