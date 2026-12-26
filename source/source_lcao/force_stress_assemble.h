#ifndef FORCE_STRESS_ASSEMBLE_H
#define FORCE_STRESS_ASSEMBLE_H

#include "force_stress_lcao.h"
#include "source_estate/module_pot/potential_new.h"

// Free functions that assemble the per-term LCAO force/stress parts into the
// total force/stress matrices and print the breakdown. These functions are
// independent of the electronic template type T.

class UnitCell;
namespace ModuleSymmetry
{
class Symmetry;
}
namespace vdw
{
struct VdwResult;
}

namespace LCAO_domain
{

// Assemble the force/stress results.
void assemble_force(
    const UnitCell &ucell,
    const vdw::VdwResult *vdw_result,
    const Exx_Info &exx_info,
    ModuleSymmetry::Symmetry *symm,
    const LCAOForceParts &parts,
    const bool dipole_gauge,
    ModuleBase::matrix &fcs,
    ModuleBase::Vector3<double> &net_force);

void assemble_stress(
    const UnitCell &ucell,
    const vdw::VdwResult *vdw_result,
    const Exx_Info &exx_info,
    ModuleSymmetry::Symmetry *symm,
    const LCAOStressParts &sparts,
    const elecstate::Potential &potential,
    ModuleBase::matrix &scs,
    ModuleBase::matrix &raw_stress);

void print_force(
    const UnitCell &ucell,
    const bool istestf,
    const vdw::VdwResult *vdw_result,
    const LCAOForceParts &parts,
    const DeePKSForceStressLabels &labels,
    const double force_threshold,
    const ModuleBase::Vector3<double> &net_force,
    ModuleBase::matrix &fcs);

void print_stress(
    const UnitCell &ucell,
    const bool istests,
    const vdw::VdwResult *vdw_result,
    const Exx_Info &exx_info,
    const LCAOStressParts &sparts,
    const DeePKSForceStressLabels &labels,
    const ModuleBase::matrix &scs);

} // namespace LCAO_domain

#endif
