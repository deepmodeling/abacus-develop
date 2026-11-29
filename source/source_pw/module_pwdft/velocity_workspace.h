#ifndef HAMILT_VELOCITY_WORKSPACE_H
#define HAMILT_VELOCITY_WORKSPACE_H

#include "source_base/module_container/ATen/core/tensor.h"
#include "source_pw/module_pwdft/vnl_pw.h"

namespace hamilt
{
/** @brief Reusable projection storage and device contraction for a velocity operator. */
template <typename Real, typename Device>
class VelocityWorkspace
{
  private:
    using Complex = std::complex<Real>;
    ct::Tensor coefficients_;
    std::vector<Complex> host_;

  public:
    /**
     * @brief Share beta and momentum-gradient overlaps between electronic velocity and RT-TDDFT nuclear derivatives.
     * nderiv counts blocks after beta, including the Hessian blocks required by RT-TDDFT force sampling.
     * beta_proj optionally supplies already pool-reduced overlaps from a PW RT-TDDFT Hamiltonian action.
     */
    Complex *project(
        const Complex *beta,
        const Complex *grad,
        const Complex *psi,
        const int &npw,
        const int &ld,
        const int &nkb,
        const int &cols,
        const int &nderiv,
        const int &ncomp,
        const Complex *beta_proj);

    /**
     * @brief Reduce the requested overlap blocks and contract the first ncomp blocks with D.
     * bands counts spin-component columns; beta_reduced skips reduction of reused beta overlaps.
     * ncomp=4 includes D-weighted gradients, ncomp=1 computes only D*B, and ncomp=0 only reduces overlaps.
     * PW RT-TDDFT uses ncomp=0 on non-root pool ranks while the pool root accumulates observables.
     */
    void contract(
        const UnitCell &cell,
        const pseudopot_cell_vnl &pp,
        const int &spin,
        const int &bands,
        const int &npol,
        const int &nderiv,
        const int &ncomp,
        const Real &scale,
        const ModulePW::PW_Basis_K &basis,
        Complex *buffer,
        const bool &beta_reduced);
};
} // namespace hamilt
#endif
