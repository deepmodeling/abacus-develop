#ifndef RIRS_GAMMA_KERNEL_H
#define RIRS_GAMMA_KERNEL_H

#include "source_hamilt/module_xc/exx_info_ri.h"
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace rirs
{
inline double split_parameter(const char* text, double omega)
{
    if (!text) return 0.;
    size_t end=0;
    const double gamma=std::stod(text,&end);
    if (end!=std::string(text).size() || !std::isfinite(gamma) || !(gamma>omega))
        throw std::invalid_argument("RI-RS needs finite RIRS_GAMMA > omega in inverse bohr");
    return gamma;
}

inline CoulombParam short_range_terms(double gamma)
{
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    std::ostringstream value;
    value<<std::setprecision(17)<<gamma;
    return {{Type::Erfc,{{{"omega",value.str()},{"alpha","1"},{"singularity_correction","limits"}}}}};
}

inline double gamma_omega(const decltype(Exx_Info_RI::coulomb_param)& settings)
{
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    if (settings.size() != 1 || !settings.count(Type::Erfc) || settings.at(Type::Erfc).size() != 1)
        throw std::invalid_argument("RI-RS Gamma requires exactly one Erfc kernel");
    const std::map<std::string, std::string>& kernel = settings.at(Type::Erfc).front();
    const std::string& correction = kernel.at("singularity_correction");
    if ((correction != "limits" && correction != "massidda" && correction != "carrier") || kernel.count("Rcut"))
        throw std::invalid_argument("RI-RS Gamma requires an untruncated Erfc kernel");
    const std::string& text = kernel.at("omega");
    size_t end = 0;
    const double omega = std::stod(text, &end);
    if (end != text.size() || !std::isfinite(omega) || !(omega > 0.))
        throw std::invalid_argument("RI-RS Gamma requires a finite positive omega");
    return omega;
}
}
#endif
