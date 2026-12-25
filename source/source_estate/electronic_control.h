#ifndef ABACUS_ELECTRONIC_CONTROL_H
#define ABACUS_ELECTRONIC_CONTROL_H

class UnitCell;
class surchem;
struct Input_para;
namespace ModulePW
{
class PW_Basis;
}
namespace ModuleBase
{
class matrix;
}

namespace elecstate
{
class ElecState;
struct Efermi;

// One rank-local evaluation. The caller owns the step and publishes it only
// after the solver has applied the request and collected the physical result.
struct ElectronicStep
{
    double requested_nelect = 0.0;
    bool two_fermi = false;
    int axis = -1;
    double minimum_A = 0.0;
    double maximum_A = 0.0;

    double occupied_nelect = 0.0;
    double fermi_ry = 0.0;
    double reference_ry = 0.0;
    bool request_applied = false;
    bool result_ready = false;
};

// Generic interface for a solver that can evaluate one requested electronic
// state. The interface contains no transport or driver concepts.
class ElectronicStepEvaluator
{
  public:
    virtual ~ElectronicStepEvaluator() = default;

    virtual bool runner(
        UnitCell &cell,
        int istep,
        ElectronicStep &step,
        double &energy_ry,
        ModuleBase::matrix &force) = 0;
};

void prepare_electronic_step(
    const UnitCell &cell,
    ElecState *electrons,
    ElectronicStep &step,
    const Input_para &input);
// Call after nuclear forces: constructing the reference updates electric-field state.
void complete_electronic_step(
    const UnitCell &cell,
    ElecState *electrons,
    ModulePW::PW_Basis *basis,
    const surchem &solvent,
    const Input_para &input,
    bool converged,
    ElectronicStep &step);

void update_electron_count(
    ElecState &electrons,
    double nelect,
    int nspin,
    double nupdown,
    bool two_fermi);
double electronic_chemical_potential(const Efermi &fermi, bool two_fermi);
} // namespace elecstate

#endif
