#ifndef DEEPKS_FPRE_H
#define DEEPKS_FPRE_H

#ifdef __MLALGO

#include "deepks_param.h"
#include "source_base/complexmatrix.h"
#include "source_base/intarray.h"
#include "source_base/matrix.h"
#include "source_base/timer.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <torch/script.h>
#include <torch/torch.h>

namespace DeePKS_domain
{
//------------------------
// deepks_fpre.cpp
//------------------------

// This file contains 2 subroutines for calculating,
// 1. cal_gdmx, calculating gdmx
// 2. cal_gvx : gvx is used for training with force label, which is gradient of descriptors,
//       calculated by d(des)/dX = d(pdm)/dX * d(des)/d(pdm) = gdmx * gvdm
//       using einsum

// calculate the gradient of pdm with regard to atomic positions
// d/dX D_{Inl,mm'}
template <typename TK>
void cal_gdmx(const int nks,
              const DeePKS_Param& deepks_param,
              const std::vector<ModuleBase::Vector3<double>>& kvec_d,
              std::vector<hamilt::HContainer<double>*> phialpha,
              const hamilt::HContainer<double>* dmr,
              const UnitCell& ucell,
              const LCAO_Orbitals& orb,
              const Parallel_Orbitals& pv,
              const Grid_Driver& GridD,
              torch::Tensor& gdmx);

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
// Calculate descriptor derivatives for force labels.
template <typename TK>
torch::Tensor cal_force_precalc(
    const int nks,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const DeePKS_Param &param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const hamilt::HContainer<double> *dmr,
    const std::vector<torch::Tensor> &gevdm,
    torch::Tensor &gdmx,
    const int rank);

} // namespace DeePKS_domain
#endif
#endif