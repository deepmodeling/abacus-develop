#ifndef ABACUS_SOCKET_CP_H
#define ABACUS_SOCKET_CP_H

#include "source_base/matrix.h"
#include "source_estate/electronic_control.h"
#include <string>

class UnitCell;
struct Input_para;
struct System_para;
namespace ModuleESolver
{
class ESolver_FP;
}
namespace SocketCP
{
struct ElectronControlConfig
{
    bool enabled = false;
    int axis = -1;
    double min_angstrom = 0.0;
    double max_angstrom = 0.0;
};

struct Observables
{
    double fermi_eV = 0.0;
    double nelect = 0.0;
    bool has_workfunction = false;
    double reference_eV = 0.0;
    double workfunction_eV = 0.0;
};

// Apply one external electron-number request and evaluate the current geometry.
void run_electronic_step(
    ModuleESolver::ESolver_FP &solver,
    elecstate::ElectronicStep &step,
    UnitCell &cell,
    const Input_para &input,
    const System_para &system,
    int functional_type,
    int istep,
    double &energy_ry,
    ModuleBase::matrix &force);

ElectronControlConfig parse_init(const std::string &metadata);
double checked_nelect(const ElectronControlConfig &config, double nelect, int flags);
// Converts only the physical result completed after this frame's force calculation.
Observables collect_observables(const ElectronControlConfig &config, const elecstate::ElectronicStep &step);
// Serializes only the completed frame, without calling the solver or MPI.
std::string serialize_observables(const Observables &feedback);
} // namespace SocketCP

#endif
