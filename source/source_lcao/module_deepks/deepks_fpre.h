#ifndef DEEPKS_FPRE_H
#define DEEPKS_FPRE_H

#ifdef __MLALGO

#include "deepks_param.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <torch/script.h>
#include <torch/torch.h>

namespace DeePKS_domain
{
//------------------------
// deepks_fpre.cpp
//------------------------

// Compute dD/dX and dD/d(strain) in one pass. Only rank zero receives the summed derivatives.
template <typename TK>
void cal_pdm_gradients(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const hamilt::HContainer<double> &dmr,
    const bool force,
    const bool stress,
    torch::Tensor &gdmx,
    torch::Tensor &gdmepsl);

/// calculates gradient of descriptors w.r.t atomic positions
///----------------------------------------------------
/// m, n: 2*l+1
/// v: eigenvalues of dm , 2*l+1
/// a,b: natom
///  - (a: the center of descriptor orbitals
///  - b: the atoms whose force being calculated)
/// gevdm*gdmx->gvx
///----------------------------------------------------
void cal_gvx(const int nat,
             const DeePKS_Param& deepks_param,
             const std::vector<torch::Tensor>& gevdm,
             const torch::Tensor& gdmx,
             torch::Tensor& gvx,
             const int rank);

// For deepks_grad: generate the force metric A^T A with A = -flat(gvx).
void cal_gvx_square(const torch::Tensor &gvx, torch::Tensor &gvx_square);

} // namespace DeePKS_domain
#endif
#endif
