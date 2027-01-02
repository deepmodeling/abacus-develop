#include "socket_cp.h"
#include "source_base/constants.h"
#include "source_base/formatter.h"
#include "source_base/tool_quit.h"
#include "source_esolver/esolver_fp.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/system_parameter.h"

#include <cmath>
#include <iomanip>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>

namespace
{
std::string trim(const std::string &text)
{
    const std::string::size_type begin = text.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos)
    {
        return "";
    }
    const std::string::size_type length = text.find_last_not_of(" \t\r\n") - begin + 1;
    return text.substr(begin, length);
}

double parse_init_number(const std::map<std::string, std::string> &tokens, const std::string &field)
{
    const std::map<std::string, std::string>::const_iterator found = tokens.find(field);
    if (found == tokens.end())
    {
        const std::string message = "constant-potential INIT requires " + field;
        throw std::runtime_error(message);
    }
    std::istringstream in(found->second);
    in.imbue(std::locale::classic());
    double value = 0.0;
    if (!(in >> value) || !std::isfinite(value))
    {
        const std::string message = "INIT " + field + " must be finite and numerical";
        throw std::runtime_error(message);
    }
    in >> std::ws;
    if (!in.eof())
    {
        const std::string message = "invalid trailing data in INIT " + field;
        throw std::runtime_error(message);
    }
    return value;
}
} // namespace

namespace SocketCP
{
void run_electronic_step(
    ModuleESolver::ESolver_FP &solver,
    elecstate::ElectronicStep &step,
    UnitCell &cell,
    const Input_para &inp,
    const System_para &system,
    int functional_type,
    int istep,
    double &energy_ry,
    ModuleBase::matrix &force)
{
    if (step.result_ready)
    {
        throw std::runtime_error("electron control requires a new electronic step");
    }
    const double nelect = step.requested_nelect;
    if (inp.assume_isolated == "makov-payne")
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "constant-potential electron control is incompatible with the energy-only Makov-Payne correction");
    }
    const bool ks_basis = inp.esolver_type == "ksdft" && (inp.basis_type == "pw" || inp.basis_type == "lcao");
    const bool cpu_double = inp.device == "cpu" && inp.precision == "double";
    const bool extra_terms = inp.sc_mag_switch || inp.deepks_scf || inp.rpa || inp.rdmft || inp.dft_plus_dmft;
    if (!ks_basis || !cpu_double || system.use_uspp || extra_terms)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "constant-potential control requires CPU double-precision PW/LCAO KSDFT with "
            "norm-conserving pseudopotentials; specialized solver corrections are not supported");
    }
    if (inp.basis_type == "pw" && inp.dfthalf_type == 1)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential PW calculations do not support DFT-1/2 forces");
    }
    if (!inp.vl_in_h || !inp.vion_in_h || !inp.vh_in_h)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential calculations require vl_in_h, vion_in_h and vh_in_h");
    }
    if (!inp.vnl_in_h)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential forces require vnl_in_h=1 for nonlocal pseudopotentials");
    }
    if (inp.test_skip_ewald)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential forces require test_skip_ewald=0 to include the Ewald energy");
    }
    if (inp.basis_type == "lcao" &&
        (inp.dm_to_rho || inp.ks_solver == "pexsi" || inp.ks_solver == "cusolver" || inp.ks_solver == "cusolvermp"))
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential LCAO requires dm_to_rho=0 and a CPU eigensolver "
                                   "that computes band occupations and the Fermi level");
    }
    if (functional_type < 1 || functional_type > 5)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "constant-potential control requires a supported KS exchange-correlation functional");
    }
    if (inp.basis_type == "pw" && (functional_type == 3 || functional_type == 5))
    {
        // SCAN0 temporarily reports the semilocal SCAN type during preconvergence.
        const std::string functional = FmtCore::lower(inp.dft_functional);
        if (functional_type == 5 || xc_uses_exact_exchange(functional))
        {
            ModuleBase::WARNING_QUIT("run_electronic_step", "constant-potential PW hybrid meta-GGA is unsupported");
        }
    }
    if (inp.dft_plus_u != 0 && inp.dft_plus_u != 1)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential forces require dft_plus_u=1; "
                                   "the legacy dft_plus_u=2 force implementation is unavailable");
    }
    if (inp.dft_plus_u &&
        (inp.init_occ_mat < 0 || inp.init_occ_mat > 1 || inp.yukawa_potential || system.uramping > 0.0))
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "constant-potential DFT+U requires fixed Hubbard U and self-consistent occupations "
                                   "(init_occ_mat=0/1, yukawa_potential=false, uramping disabled)");
    }
    if (inp.init_chg == "dm_no_renormalize")
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "electron-number control requires charge-density renormalization");
    }
    if (inp.nspin != 1 && inp.nspin != 2)
    {
        ModuleBase::WARNING_QUIT("run_electronic_step", "constant-potential control supports only nspin=1 or 2");
    }
    if (inp.ocp || inp.nbands <= 0 || !std::isfinite(nelect) || nelect <= 0.0)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step", "invalid total electron number, band capacity, or fixed occupation array");
    }
    const bool two_fermi = system.two_fermi;
    if (two_fermi && inp.nspin != 2)
    {
        ModuleBase::WARNING_QUIT("run_electronic_step", "two_fermi electron control requires nspin=2");
    }
    // A shared Fermi level uses the total capacity of both spin channels.
    const double nupdown = two_fermi ? inp.nupdown : 0.0;
    const double up = 0.5 * (nelect + nupdown);
    const double down = 0.5 * (nelect - nupdown);
    const bool valid_spin = up > 0.0 && down > 0.0 && up <= inp.nbands && down <= inp.nbands;
    if (!valid_spin)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "electron number exceeds band capacity or gives invalid spin populations; increase nbands");
    }
    const bool fixed = inp.smearing_method == "fixed";
    if (!fixed && (up == inp.nbands || down == inp.nbands))
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "smearing requires spare band capacity to determine the Fermi level; increase nbands");
    }
    if (fixed && (up != std::floor(up) || down != std::floor(down)))
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "fractional electron populations per occupied band require a smearing occupation method");
    }
    step.two_fermi = two_fermi;
    solver.get_electronic_control().prepare(cell, inp, step);
    solver.runner(cell, istep);
    if (!solver.conv_esolver)
    {
        throw std::runtime_error("SCF did not converge; refusing to return constant-potential results");
    }
    energy_ry = solver.cal_energy();
    solver.cal_force(cell, force);
    step = solver.get_electronic_control().complete(cell, inp, solver.conv_esolver);
    if (!std::isfinite(energy_ry))
    {
        throw std::runtime_error("socket energy is not finite");
    }
}

ElectronControlConfig parse_init(const std::string &metadata)
{
    const std::string init_fields[] = {
        "NELECT", "neutral_electrons", "potential_average_axis", "potential_average_min_A", "potential_average_max_A"};
    std::map<std::string, std::string> tokens;
    std::istringstream input(metadata);
    std::string token;
    while (std::getline(input, token, ','))
    {
        token = trim(token);
        const std::string::size_type colon = token.find(':');
        const std::string field_text = token.substr(0, colon);
        const std::string field = trim(field_text);
        for (const std::string &known : init_fields)
        {
            if (field != known)
            {
                continue;
            }
            if (colon == std::string::npos || tokens.count(field))
            {
                const std::string message = "missing separator or duplicate constant-potential INIT token: " + field;
                throw std::runtime_error(message);
            }
            const std::string::size_type value_begin = colon + 1;
            const std::string value_text = token.substr(value_begin);
            tokens[field] = trim(value_text);
        }
    }
    ElectronControlConfig config;
    if (tokens.empty())
    {
        return config;
    }
    config.enabled = true;
    if (parse_init_number(tokens, "NELECT") <= 0.0)
    {
        throw std::runtime_error("INIT NELECT must be positive");
    }
    if (parse_init_number(tokens, "neutral_electrons") <= 0.0)
    {
        throw std::runtime_error("INIT neutral_electrons must be positive");
    }
    if (tokens.count("potential_average_axis") || tokens.count("potential_average_min_A") ||
        tokens.count("potential_average_max_A"))
    {
        const std::string axis = tokens["potential_average_axis"];
        if (axis.size() != 1 || axis[0] < 'x' || axis[0] > 'z')
        {
            throw std::runtime_error("INIT potential_average_axis must be x, y or z");
        }
        config.axis = axis[0] - 'x';
        config.min_angstrom = parse_init_number(tokens, "potential_average_min_A");
        config.max_angstrom = parse_init_number(tokens, "potential_average_max_A");
        if (config.min_angstrom < 0.0 || config.max_angstrom <= config.min_angstrom)
        {
            throw std::runtime_error("INIT potential window must satisfy 0 <= min < max");
        }
    }
    return config;
}

double checked_nelect(const ElectronControlConfig &config, double nelect, int flags)
{
    if (!config.enabled)
    {
        throw std::runtime_error("CHGDATA requires constant-potential INIT metadata");
    }
    if (!std::isfinite(nelect) || nelect <= 0.0)
    {
        throw std::runtime_error("CHGDATA total electron number must be finite and positive");
    }
    constexpr int ne_electrode = 2;
    if (flags != 0 && flags != ne_electrode)
    {
        throw std::runtime_error("CHGDATA flags must be 0 or 2; bit 0 is reserved");
    }
    if (flags & ne_electrode)
    {
        throw std::runtime_error("ABACUS Ne-electrode CHGDATA is not supported");
    }
    return nelect;
}

Observables collect_observables(const ElectronControlConfig &config, const elecstate::ElectronicStep &step)
{
    if (!config.enabled)
    {
        throw std::runtime_error("electronic observables require constant-potential INIT");
    }
    if (!step.request_applied || !step.result_ready)
    {
        throw std::runtime_error("ESolver did not complete this frame's electronic observables");
    }
    Observables feedback;
    feedback.fermi_eV = step.fermi_ry * ModuleBase::Ry_to_eV;
    feedback.nelect = step.occupied_nelect;
    if (!std::isfinite(feedback.fermi_eV) || !std::isfinite(feedback.nelect) || feedback.nelect <= 0.0)
    {
        throw std::runtime_error("invalid constant-potential electronic observables");
    }
    feedback.has_workfunction = config.axis >= 0;
    if (feedback.has_workfunction)
    {
        feedback.reference_eV = step.reference_ry * ModuleBase::Ry_to_eV;
        feedback.workfunction_eV = feedback.reference_eV - feedback.fermi_eV;
        if (!std::isfinite(feedback.reference_eV) || !std::isfinite(feedback.workfunction_eV))
        {
            throw std::runtime_error("non-finite workfunction");
        }
    }
    return feedback;
}

std::string serialize_observables(const Observables &feedback)
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17) << "{\"fermi_level_eV\":" << feedback.fermi_eV << ",\"nelect\":" << feedback.nelect;
    if (feedback.has_workfunction)
    {
        out << ",\"workfunction_eV\":" << feedback.workfunction_eV
            << ",\"electrostatic_reference_eV\":" << feedback.reference_eV;
    }
    out << "}";
    return out.str();
}
} // namespace SocketCP
