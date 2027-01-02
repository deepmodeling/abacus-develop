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
void ElectronicControl::prepare(const UnitCell &cell, const Input_para &input, const ElectronicStep &request)
{
    if (!available() || !electrons_->charge || !electrons_->pot || !electrons_->charge->rhopw)
    {
        throw std::runtime_error("electronic state is not initialized for electron control");
    }
    ElectronicStep &step = electrons_->electronic_step;
    if (step.request_applied)
    {
        throw std::runtime_error("an electronic step is already active");
    }
    if (request.axis >= 0)
    {
        pot_window_planes(cell, *electrons_->charge->rhopw, request.axis, request.min_angstrom, request.max_angstrom);
    }

    step.requested_nelect = request.requested_nelect;
    step.two_fermi = request.two_fermi;
    step.axis = request.axis;
    step.min_angstrom = request.min_angstrom;
    step.max_angstrom = request.max_angstrom;
    ParamUpdater::update_nelect(step.requested_nelect);
    update_electron_count(*electrons_, step.requested_nelect, input.nspin, input.nupdown, step.two_fermi);
    step.request_applied = true;
}

ElectronicStep ElectronicControl::complete(const UnitCell &cell, const Input_para &input, bool converged)
{
    if (!available() || !electrons_->electronic_step.request_applied || !converged)
    {
        throw std::runtime_error("electronic observables require an applied request and a converged SCF state");
    }

    const ElecState &electrons = *electrons_;
    ElectronicStep step = electrons.electronic_step;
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
            cell, *electrons.charge->rhopw, *electrons.charge, *electrons.pot, input, step.axis, step.min_angstrom,
            step.max_angstrom);
    }
    step.result_ready = true;
    electrons_->electronic_step = ElectronicStep();
    return step;
}

void update_electron_count(
    ElecState &electrons,
    double nelect,
    int nspin,
    double nupdown,
    bool two_fermi)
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
