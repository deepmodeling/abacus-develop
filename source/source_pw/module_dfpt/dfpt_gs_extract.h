#ifndef DFPT_GS_EXTRACT_H
#define DFPT_GS_EXTRACT_H

#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_pw/module_dfpt/dfpt_xc_response.h"

#include <memory>
#include <vector>

namespace ModuleDFPT
{

/// Extract the converged effective potential (row 0) from the smooth-grid
/// matrix into a contiguous vector on the shared rho grid.
std::vector<double> extract_veff_smooth(const ModuleBase::matrix &veff_smooth, int nrxx);

/// Guard the ground-state functional: the first-order XC kernel supports
/// LDA and GGA only. Abort with a diagnostic naming the functional and its
/// type when the response channels are not implemented.
void validate_xc_functional(const UnitCell &ucell);

/// Linearize the XC potential at the converged valence plus core density.
std::unique_ptr<XC_First_Order> build_xc_kernel(const Charge &charge, const ModulePW::PW_Basis &rho_basis);

/// Evaluate the ground-state XC potential on the rho grid (the same
/// density the first-order kernel linearizes around) when some species
/// carries a nonlinear core correction; consumed by the nlcc diagonal
/// 2n+1 term. Returns an empty vector when no species needs it.
std::vector<double> build_nlcc_vxc(
    const UnitCell &ucell,
    const Charge &charge,
    ModulePW::PW_Basis &rho_basis,
    int gga_grad);

} // namespace ModuleDFPT

#endif // DFPT_GS_EXTRACT_H
