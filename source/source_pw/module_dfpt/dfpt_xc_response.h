#ifndef DFPT_XC_RESPONSE_H
#define DFPT_XC_RESPONSE_H

#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"

#include <complex>
#include <vector>

namespace ModuleDFPT
{

/// Real-space derivatives of the XC energy density F(n, sigma) in Ry,
/// with sigma = |grad n|^2 at the ground-state valence plus core density.
class XC_First_Order
{
  public:
    const ModulePW::PW_Basis *ground_basis = nullptr; ///< Borrowed for the lifetime of the response.
    int func_type = 0;                                ///< XC_Functional convention, 1 for LDA and 2 for GGA.
    std::vector<double> k_rr;                         ///< F_nn, the only field needed for LDA.
    std::vector<double> k_sr;                         ///< 2 F_n,sigma
    std::vector<double> k_ss;                         ///< 4 F_sigma,sigma
    std::vector<double> k_s;                          ///< 2 F_sigma
    std::vector<std::vector<double>> grho_r;          ///< Cartesian ground-state density gradient.
};

bool valid_xc_kernel(const XC_First_Order &xc_kernel, const ModulePW::PW_Basis &response_basis);

/// Apply the kernel to a periodic complex amplitude. q_cart is in units of 2 pi / lat0.
/// Both arrays must span the local grid. Invalid or aliased arrays leave dvxc_r unchanged.
bool compute_dvxc(
    const XC_First_Order &xc_kernel,
    const ModulePW::PW_Basis &response_basis,
    const ModuleBase::Vector3<double> &q_cart,
    const std::vector<std::complex<double>> &drho_r,
    std::vector<std::complex<double>> &dvxc_r);

} // namespace ModuleDFPT

#endif // DFPT_XC_RESPONSE_H
