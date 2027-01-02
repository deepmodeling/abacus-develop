#ifndef GENERAL_EXX_INFO_H
#define GENERAL_EXX_INFO_H

#include "coulomb_config.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

struct ExxFunctionalDefaults
{
    std::vector<std::string> fock_alpha;
    std::vector<std::string> erfc_alpha;
    std::vector<std::string> erfc_omega;
    std::string radial_extent;
    std::string singularity_correction;
};

inline const std::map<std::string, ExxFunctionalDefaults> &exx_functional_default_table()
{
    // Fock alpha, Erfc alpha, Erfc omega, radial extent, LCAO singularity correction.
    static const std::map<std::string, ExxFunctionalDefaults> defaults = {
        {"hf", {{"1"}, {}, {}, "5", "spencer"}},
        {"muller", {{"1"}, {}, {}, "5", "spencer"}},
        {"power", {{"1"}, {}, {}, "5", "spencer"}},
        {"pbe0", {{"0.25"}, {}, {}, "5", "spencer"}},
        {"scan0", {{"0.25"}, {}, {}, "5", "spencer"}},
        {"b3lyp", {{"0.2"}, {}, {}, "1", "spencer"}},
        {"hse", {{}, {"0.25"}, {"0.11"}, "1.5", "limits"}},
        {"cwp22", {{}, {"1"}, {"0.11"}, "1.5", "limits"}},
        {"wp22", {{"1"}, {"-1"}, {"0.11"}, "5", "spencer"}},
        {"lc_pbe", {{"1"}, {"-1"}, {"0.33"}, "1", "spencer"}},
        {"lc_wpbe", {{"1"}, {"-1"}, {"0.4"}, "1", "spencer"}},
        {"lrc_wpbe", {{"1"}, {"-1"}, {"0.3"}, "1", "spencer"}},
        {"lrc_wpbeh", {{"1"}, {"-0.8"}, {"0.2"}, "1", "spencer"}},
        {"cam_pbeh", {{"0.2"}, {"0.8"}, {"0.7"}, "1", "spencer"}},
    };
    return defaults;
}

inline std::string exx_name_lower(const std::string &functional)
{
    std::string name = functional;
    std::transform(
        name.begin(), name.end(), name.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return name;
}

/// Accept the Libxc names for the same short-range HSE06 operator.
inline bool is_hse06(const std::string &functional)
{
    const std::string name = exx_name_lower(functional);
    if (name == "hse")
    {
        return true;
    }
    return name == "hyb_gga_xc_hse06" || name == "xc_hyb_gga_xc_hse06";
}

inline std::string rirs_xc_name(const std::string &functional)
{
    return is_hse06(functional) ? "hse" : exx_name_lower(functional);
}

inline bool rirs_screened(const std::string &functional)
{
    const std::string name = rirs_xc_name(functional);
    return name == "hse" || name == "cwp22";
}

inline ExxFunctionalDefaults exx_functional_defaults(const std::string &functional, const std::string &basis_type)
{
    const std::string name = exx_name_lower(functional);
    const std::map<std::string, ExxFunctionalDefaults> &table = exx_functional_default_table();
    const std::map<std::string, ExxFunctionalDefaults>::const_iterator found = table.find(name);
    if (found == table.end())
    {
        return {{}, {}, {}, "1", "default"};
    }
    ExxFunctionalDefaults defaults = found->second;
    if (basis_type == "pw" && defaults.singularity_correction == "spencer")
    {
        defaults.singularity_correction = "gygi";
    }
    return defaults;
}

/// Identify functionals that assemble a nonlocal Fock term. The name is lowercase.
inline bool xc_uses_exact_exchange(const std::string &functional)
{
    return exx_functional_default_table().count(functional) != 0;
}

/// General EXX configuration, independent of basis type.
/// Contains the fields needed by both PW and LCAO EXX calculations.
struct General_Exx_Info
{
    bool cal_exx = false;

    CoulombParam coulomb_param;

    // Fock:
    //      "alpha":        "0"
    //      "singularity_correction":   "limits" / "spencer" / "revised_spencer" / "massidda" / "carrier"
    //      "lambda":       "0.3"
    //      "Rcut"
    // Erfc:
    //      "alpha":        "0"
    //      "omega":        "0.11"
    //      "singularity_correction":   "limits" / "spencer" / "revised_spencer"
    //      "Rcut"

    Conv_Coulomb_Pot_K::Ccp_Type ccp_type;
    double hybrid_alpha = 0.25;
    double hse_omega = 0.11;
    double mixing_beta_for_loop1 = 1.0;

    bool separate_loop = true;
    size_t hybrid_step = 1;

    // PW EXX operator configuration:
    bool exxace = false;             // ACE acceleration of the EXX operator (INPUT exxace)
    bool gamma_extrapolation = true; // INPUT exx_gamma_extra
    double ecut_exx = 0.0;           // resolved EXX cutoff (Ry): ecutexx when set, else ecutrho
    bool ecutexx_user_set = false;   // ecutexx explicitly set (controls small-grid fallback warnings)
    int exx_batch_size = 0;          // band chunk width of the batched EXX path; 0 = all bands
};

/// Forward declaration for Input_para (full definition in input_parameter.h)
struct Input_para;

/// Initialize General_Exx_Info from input parameters.
/// Returns true if opt_orb mode is requested (generate_opt_orb).
bool init_general_exx_info(General_Exx_Info &info, const Input_para &inp);

#endif // GENERAL_EXX_INFO_H
