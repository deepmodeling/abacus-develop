#ifndef DFPT_XC_ANALYTIC_H
#define DFPT_XC_ANALYTIC_H

#ifdef __LIBXC

#include "dfpt_xc_response.h"

#include <memory>
#include <vector>

namespace ModuleDFPT
{

/// Linearize at the ground-state valence plus core density. Pass one parameter
/// list and signed weight per functional, or two empty vectors for defaults.
/// An unsupported component or invalid configuration returns a null kernel.
std::unique_ptr<XC_First_Order> make_xc_kernel(
    const std::vector<int> &func_id,
    int func_type,
    const std::vector<double> &rho0_r,
    const ModulePW::PW_Basis &ground_basis,
    const std::vector<std::vector<double>> &ext_params,
    const std::vector<double> &weights);

} // namespace ModuleDFPT

#endif // __LIBXC
#endif // DFPT_XC_ANALYTIC_H
