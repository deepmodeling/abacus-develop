#include "electronic_control.h"

#include "elecstate.h"
#include "electronic_occupations.h"
#include "module_pot/elpot.h"
#include "param_update.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cmath>
#include <stdexcept>

namespace elecstate
{
void prepare_electronic_step(
    const UnitCell &cell, ElecState &electrons, ElectronicStep &step, const Input_para &input)
{
    if (step.active)
    {
        throw std::runtime_error("an electronic step is already active");
    }
    if (!electrons.charge || !electrons.pot || !electrons.charge->rhopw)
    {
        throw std::runtime_error("electronic state is not initialized for electron control");
    }
    if (step.axis >= 0)
    {
        potential_window_planes(cell, *electrons.charge->rhopw, step.axis, step.minimum_A, step.maximum_A);
    }

    step.two_fermi = input.nspin == 2 && PARAM.globalv.two_fermi;
    ParamUpdater::update_nelect(step.requested_nelect);
    update_electron_count(electrons, step.requested_nelect, input.nspin, input.nupdown, step.two_fermi);
    step.active = true;
    step.request_applied = true;
}

void complete_electronic_step(
    const UnitCell &cell, ElecState &electrons, const Input_para &input, bool converged, ElectronicStep &step)
{
    if (step.result_ready)
    {
        throw std::runtime_error("electronic observables have already been collected");
    }
    if (!step.request_applied || !converged || !electrons.charge || !electrons.pot || !electrons.charge->rhopw)
    {
        throw std::runtime_error("electronic observables require an applied request and a converged SCF state");
    }

    const int npool = input.kpar * input.bndpar;
    const std::string error = check_occupations(
        electrons.wg, step.requested_nelect, npool, electrons.charge->rhopw->poolnproc, step.occupied_nelect);
    if (!error.empty())
    {
        ModuleBase::WARNING_QUIT("check_occupations", error);
    }
    step.fermi_ry = electronic_chemical_potential(electrons.eferm, step.two_fermi);
    if (step.axis >= 0)
    {
        step.reference_ry = electrostatic_reference(
            cell, *electrons.charge->rhopw, *electrons.charge, *electrons.pot, input, step.axis, step.minimum_A,
            step.maximum_A);
    }
    step.result_ready = true;
}

void update_electron_count(ElecState &electrons, double nelect, int nspin, double nupdown, bool two_fermi)
{
    electrons.eferm.two_efermi = two_fermi;
    electrons.init_nelec_spin(nspin, nelect, nupdown);
}

double electronic_chemical_potential(const Efermi &fermi, bool two_fermi)
{
    double chemical_potential = fermi.ef;
    if (two_fermi)
    {
        chemical_potential = 0.5 * (fermi.ef_up + fermi.ef_dw);
    }
    if (!std::isfinite(chemical_potential))
    {
        throw std::runtime_error("non-finite SCF chemical potential");
    }
    return chemical_potential;
}
} // namespace elecstate
