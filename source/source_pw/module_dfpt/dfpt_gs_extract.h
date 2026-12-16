#ifndef DFPT_GS_EXTRACT_H
#define DFPT_GS_EXTRACT_H

#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_pw/module_dfpt/dfpt_rho.h"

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

/// Build the first-order XC kernel around the converged ground-state
/// density. With libxc this is the analytic kernel (second derivatives
/// in the dgradcorr form); the linearization point is valence plus the
/// nonlinear core correction density (the same density PotXC_FDM adds
/// the core to). Returns null without libxc: the ESolver layer then
/// constructs its finite-difference kernel directly. The caller owns
/// the returned pointer.
XC_First_Order *build_xc_first_order(
    const UnitCell &ucell,
    const Charge &charge,
    ModulePW::PW_Basis &rho_basis,
    int nspin,
    bool domag,
    bool domag_z,
    int gga_grad,
    bool out_elf,
    double test_charge);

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
