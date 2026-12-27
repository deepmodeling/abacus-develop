#ifndef ABACUS_SOCKET_CP_H
#define ABACUS_SOCKET_CP_H

#include "source_estate/electronic_control.h"
#include "source_base/matrix.h"
#include <string>

class UnitCell;
struct Input_para;
struct System_para;
namespace ModuleESolver
{
class ESolver;
}
namespace SocketCP
{
struct Configuration
{
    bool enabled = false;
    int axis = -1;
    double minimum_A = 0.0;
    double maximum_A = 0.0;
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
    ModuleESolver::ESolver &solver,
    elecstate::ElecState &electrons,
    UnitCell &cell,
    elecstate::ElectronicStep &step,
    const Input_para &input,
    const System_para &system,
    int functional_type,
    int istep,
    double &energy_ry,
    ModuleBase::matrix &force);

Configuration parse_init(const std::string &metadata);
double checked_nelect(const Configuration &config, double nelect, int flags);
// Converts only the physical result completed after this frame's force calculation.
Observables collect_observables(const Configuration &config, const elecstate::ElectronicStep &step);
// Serializes only the completed frame, without calling the solver or MPI.
std::string serialize_observables(const Observables &feedback);
} // namespace SocketCP

#endif
