#ifndef GENERAL_EXX_INFO_H
#define GENERAL_EXX_INFO_H

#include "coulomb_config.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <string>
#include <vector>

/// Identify functionals that assemble a nonlocal Fock term. The name is lowercase.
inline bool xc_uses_exact_exchange(const std::string& functional)
{
    return functional == "hf" || functional == "pbe0" || functional == "b3lyp"
        || functional == "hse" || functional == "scan0" || functional == "muller"
        || functional == "power" || functional == "cwp22" || functional == "wp22"
        || functional == "lc_pbe" || functional == "lc_wpbe" || functional == "lrc_wpbe"
        || functional == "lrc_wpbeh" || functional == "cam_pbeh";
}

struct ExxFunctionalDefaults
{
    std::vector<std::string> fock_alpha;
    std::vector<std::string> erfc_alpha;
    std::vector<std::string> erfc_omega;
    std::string radial_extent = "1";
    std::string singularity_correction = "default";
};

inline ExxFunctionalDefaults exx_functional_defaults(const std::string &functional, const std::string &basis_type)
{
    std::string name = functional;
    std::transform(name.begin(), name.end(), name.begin(), tolower);
    ExxFunctionalDefaults defaults;
    const std::string full_range_correction = basis_type == "pw" ? "gygi" : "spencer";
    if (name == "hf" || name == "muller" || name == "power")
    {
        defaults.fock_alpha = {"1"};
        defaults.radial_extent = "5";
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "pbe0" || name == "scan0")
    {
        defaults.fock_alpha = {"0.25"};
        defaults.radial_extent = "5";
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "b3lyp")
    {
        defaults.fock_alpha = {"0.2"};
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "hse")
    {
        defaults.erfc_alpha = {"0.25"};
        defaults.erfc_omega = {"0.11"};
        defaults.radial_extent = "1.5";
        defaults.singularity_correction = "limits";
    }
    else if (name == "cwp22")
    {
        defaults.erfc_alpha = {"1"};
        defaults.erfc_omega = {"0.11"};
        defaults.radial_extent = "1.5";
        defaults.singularity_correction = "limits";
    }
    else if (name == "wp22")
    {
        defaults.fock_alpha = {"1"};
        defaults.erfc_alpha = {"-1"};
        defaults.erfc_omega = {"0.11"};
        defaults.radial_extent = "5";
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "lc_pbe")
    {
        defaults.fock_alpha = {"1"};
        defaults.erfc_alpha = {"-1"};
        defaults.erfc_omega = {"0.33"};
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "lc_wpbe")
    {
        defaults.fock_alpha = {"1"};
        defaults.erfc_alpha = {"-1"};
        defaults.erfc_omega = {"0.4"};
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "lrc_wpbe")
    {
        defaults.fock_alpha = {"1"};
        defaults.erfc_alpha = {"-1"};
        defaults.erfc_omega = {"0.3"};
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "lrc_wpbeh")
    {
        defaults.fock_alpha = {"1"};
        defaults.erfc_alpha = {"-0.8"};
        defaults.erfc_omega = {"0.2"};
        defaults.singularity_correction = full_range_correction;
    }
    else if (name == "cam_pbeh")
    {
        defaults.fock_alpha = {"0.2"};
        defaults.erfc_alpha = {"0.8"};
        defaults.erfc_omega = {"0.7"};
        defaults.singularity_correction = full_range_correction;
    }
    return defaults;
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
