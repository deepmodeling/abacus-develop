#ifndef DEEPKS_SPRE_H
#define DEEPKS_SPRE_H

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
// deepks_spre.cpp
//------------------------

// This file contains 2 subroutines for calculating,
// 1. cal_gdmepsl, calculating gdmepsl
// 2. cal_gvepsl : gvepsl is used for training with stress label, which is derivative of
//       descriptors wrt strain tensor, calculated by
//       d(des)/d\epsilon_{ab} = d(pdm)/d\epsilon_{ab} * d(des)/d(pdm) = gdmepsl * gvdm
//       using einsum

// calculate the gradient of pdm with regard to the strain tensor
// d/d\epsilon D_{Inl,mm'}
template <typename TK>
void cal_gdmepsl(const int nks,
                 const DeePKS_Param& deepks_param,
                 const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                 std::vector<hamilt::HContainer<double>*> phialpha,
                 const hamilt::HContainer<double>* dmr,
                 const UnitCell& ucell,
                 const LCAO_Orbitals& orb,
                 const Parallel_Orbitals& pv,
                 const Grid_Driver& GridD,
                 torch::Tensor& gdmepsl);

void cal_gvepsl(const int nat,
                const DeePKS_Param& deepks_param,
                const std::vector<torch::Tensor>& gevdm,
                const torch::Tensor& gdmepsl,
                torch::Tensor& gvepsl,
                const int rank);

// For deepks_grad: generate the stress metric A^T A with A = flat(gvepsl).
void cal_gvepsl_square(const torch::Tensor &gvepsl, torch::Tensor &gvepsl_square);
// Calculate descriptor derivatives for stress labels.
template <typename TK>
torch::Tensor cal_stress_precalc(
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
    torch::Tensor &gdmepsl,
    const int rank);

} // namespace DeePKS_domain
#endif
#endif