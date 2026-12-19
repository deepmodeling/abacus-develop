#include "socket_constant_potential.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "source_esolver/esolver.h"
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

double parse_init_number(const std::map<std::string, std::string> &tokens, const std::string &key)
{
    const std::map<std::string, std::string>::const_iterator found = tokens.find(key);
    if (found == tokens.end())
    {
        const std::string message = "constant-potential INIT requires " + key;
        throw std::runtime_error(message);
    }
    std::istringstream in(found->second);
    in.imbue(std::locale::classic());
    double value = 0.0;
    if (!(in >> value) || !std::isfinite(value))
    {
        const std::string message = "INIT " + key + " must be finite and numerical";
        throw std::runtime_error(message);
    }
    in >> std::ws;
    if (!in.eof())
    {
        const std::string message = "invalid trailing data in INIT " + key;
        throw std::runtime_error(message);
    }
    return value;
}
} // namespace

namespace SocketCP
{
ScopedElectronicStep::ScopedElectronicStep(elecstate::ElectronicSlot *slot, elecstate::ElectronicStep *step)
    : slot_(slot)
{
    if (slot_ == nullptr)
    {
        if (step != nullptr)
        {
            throw std::runtime_error("electronic request requires a solver slot");
        }
        return;
    }
    if (slot_->electronic_step != nullptr)
    {
        throw std::runtime_error("an electronic step is already bound to this solver");
    }
    slot_->electronic_step = step;
}

ScopedElectronicStep::~ScopedElectronicStep()
{
    if (slot_ != nullptr)
    {
        slot_->electronic_step = nullptr;
    }
}

void run_electronic_step(
    ModuleESolver::ESolver &solver,
    UnitCell &cell,
    elecstate::ElectronicStep &step,
    const Input_para &inp,
    const System_para &system,
    int functional_type,
    int istep)
{
    if (step.parameters == nullptr || step.request_applied || step.result_ready)
    {
        throw std::runtime_error("electron control requires a fresh bound electronic step");
    }
    const double nelect = step.requested_nelect;
    if (inp.assume_isolated == "makov-payne")
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "constant-potential electron control is incompatible with the energy-only Makov-Payne correction");
    }
    if (inp.esolver_type != "ksdft" || (inp.basis_type != "pw" && inp.basis_type != "lcao") || inp.device != "cpu" ||
        inp.precision != "double" || system.use_uspp || inp.sc_mag_switch || inp.deepks_scf || inp.rpa || inp.rdmft ||
        inp.dft_plus_dmft)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "constant-potential control requires CPU double-precision PW/LCAO KSDFT with "
            "norm-conserving pseudopotentials; specialized solver corrections are not supported");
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
    const double up = 0.5 * (nelect + inp.nupdown);
    const double down = 0.5 * (nelect - inp.nupdown);
    if ((two_fermi &&
            (!std::isfinite(inp.nupdown) || up <= 0.0 || down <= 0.0 || up > inp.nbands || down > inp.nbands)) ||
        nelect > 2.0 * inp.nbands)
    {
        ModuleBase::WARNING_QUIT(
            "run_electronic_step",
            "electron number exceeds band capacity or gives invalid spin populations; increase nbands");
    }
    if (inp.smearing_method == "fixed")
    {
        // Native iweights fills paired bands for a shared Fermi level and single bands per spin otherwise.
        const double paired = 0.5 * nelect;
        const bool full_bands =
            two_fermi ? up == std::floor(up) && down == std::floor(down) : paired == std::floor(paired);
        if (!full_bands)
        {
            ModuleBase::WARNING_QUIT(
                "run_electronic_step",
                "fractional electron populations per occupied band require a smearing occupation method");
        }
    }
    solver.runner(cell, istep);
    if (!step.request_applied)
    {
        throw std::runtime_error("selected ESolver did not apply the constant-potential electron request");
    }
}

Configuration parse_init(const std::string &parameters)
{
    const std::string keys[] = {
        "NELECT", "neutral_electrons", "potential_average_axis", "potential_average_min_A", "potential_average_max_A"};
    std::map<std::string, std::string> tokens;
    std::istringstream input(parameters);
    std::string token;
    while (std::getline(input, token, ','))
    {
        token = trim(token);
        const std::string::size_type colon = token.find(':');
        const std::string key_text = token.substr(0, colon);
        const std::string key = trim(key_text);
        if (key == "solvation_update_stride")
        {
            throw std::runtime_error("INIT solvation_update_stride has been removed");
        }
        for (const std::string &known : keys)
        {
            if (key != known)
            {
                continue;
            }
            if (colon == std::string::npos || tokens.count(key))
            {
                const std::string message = "missing separator or duplicate constant-potential INIT token: " + key;
                throw std::runtime_error(message);
            }
            const std::string::size_type value_begin = colon + 1;
            const std::string value_text = token.substr(value_begin);
            tokens[key] = trim(value_text);
        }
    }
    Configuration config;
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
        config.minimum_A = parse_init_number(tokens, "potential_average_min_A");
        config.maximum_A = parse_init_number(tokens, "potential_average_max_A");
        if (config.minimum_A < 0.0 || config.maximum_A <= config.minimum_A)
        {
            throw std::runtime_error("INIT potential window must satisfy 0 <= min < max");
        }
    }
    return config;
}

double checked_nelect(const Configuration &config, double nelect, int flags)
{
    if (!config.enabled)
    {
        throw std::runtime_error("CHGDATA requires constant-potential INIT metadata");
    }
    if (!std::isfinite(nelect) || nelect <= 0.0)
    {
        throw std::runtime_error("CHGDATA total electron number must be finite and positive");
    }
    if (flags != 0 && flags != 2)
    {
        throw std::runtime_error("CHGDATA flags must be 0 or 2; bit 0 is reserved");
    }
    if (flags & 2)
    {
        throw std::runtime_error("ABACUS Ne-electrode CHGDATA is not supported");
    }
    return nelect;
}

Observables collect_observables(const Configuration &config, const elecstate::ElectronicStep &step)
{
    if (!config.enabled)
    {
        throw std::runtime_error("electronic observables require constant-potential INIT");
    }
    if (!step.request_applied || !step.result_ready)
    {
        throw std::runtime_error("ESolver did not complete this frame's electronic observables");
    }
    Observables result;
    result.fermi_eV = step.fermi_ry * ModuleBase::Ry_to_eV;
    result.nelect = step.occupied_nelect;
    if (!std::isfinite(result.fermi_eV) || !std::isfinite(result.nelect) || result.nelect <= 0.0)
    {
        throw std::runtime_error("invalid constant-potential electronic observables");
    }
    result.has_workfunction = config.axis >= 0;
    if (result.has_workfunction)
    {
        result.reference_eV = step.reference_ry * ModuleBase::Ry_to_eV;
        result.workfunction_eV = result.reference_eV - result.fermi_eV;
        if (!std::isfinite(result.reference_eV) || !std::isfinite(result.workfunction_eV))
        {
            throw std::runtime_error("non-finite workfunction");
        }
    }
    return result;
}

std::string serialize_observables(const Observables &result)
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17) << "{\"fermi_level_eV\":" << result.fermi_eV << ",\"nelect\":" << result.nelect;
    if (result.has_workfunction)
    {
        out << ",\"workfunction_eV\":" << result.workfunction_eV
            << ",\"electrostatic_reference_eV\":" << result.reference_eV;
    }
    out << "}";
    return out.str();
}
} // namespace SocketCP
