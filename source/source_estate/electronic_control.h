#ifndef ABACUS_ELECTRONIC_CONTROL_H
#define ABACUS_ELECTRONIC_CONTROL_H

class UnitCell;
struct Input_para;
namespace elecstate
{
class ElecState;
struct Efermi;

// State owned by ElecState for one socket electronic evaluation.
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
    bool active = false;
    bool request_applied = false;
    bool result_ready = false;
};

void prepare_electronic_step(
    const UnitCell &cell, ElecState &electrons, ElectronicStep &step, const Input_para &input);
void complete_electronic_step(
    const UnitCell &cell, ElecState &electrons, const Input_para &input, bool converged, ElectronicStep &step);
void update_electron_count(
    ElecState &electrons,
    double nelect,
    int nspin,
    double nupdown,
    bool two_fermi);
double electronic_chemical_potential(const Efermi &fermi, bool two_fermi);
} // namespace elecstate

#endif
