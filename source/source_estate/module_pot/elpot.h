#ifndef ABACUS_ELPOT_H
#define ABACUS_ELPOT_H

#include <utility>
#include <vector>
class UnitCell;
class Charge;
struct Input_para;
class surchem;
namespace ModulePW
{
class PW_Basis;
}

namespace elecstate
{
class Potential;
// Window bounds are in angstrom along the normal to the selected cell face.
double electrostatic_reference(
    const UnitCell &cell,
    ModulePW::PW_Basis &basis,
    const Charge &charge,
    const Potential &pot,
    const Input_para &input,
    int axis,
    double min_angstrom,
    double max_angstrom);

// Same local electrostatic reference for cube output and electronic observables.
std::vector<double> electrostatic_pot(
    const UnitCell &cell,
    ModulePW::PW_Basis &basis,
    const Charge &charge,
    const double *fixed,
    const surchem *solvent,
    const Input_para &input,
    const std::vector<double> *isolated_pot,
    const std::vector<double> *solvent_pot);
// Validate [min_angstrom, max_angstrom) and return the normal cell height in angstrom.
double checked_window_height(
    const UnitCell &cell,
    int axis,
    double min_angstrom,
    double max_angstrom);
// Return the nonempty half-open interval of global FFT plane indices.
std::pair<int, int> pot_window_planes(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    int axis,
    double min_angstrom,
    double max_angstrom);
double planar_pot_average(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    const std::vector<double> &potential,
    int axis,
    double min_angstrom,
    double max_angstrom);
} // namespace elecstate
#endif
