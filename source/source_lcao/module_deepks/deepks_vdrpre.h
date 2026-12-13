#ifndef DEEPKS_VDRPRE_H
#define DEEPKS_VDRPRE_H

#ifdef __MLALGO

#include "deepks_param.h"
#include "source_base/complexmatrix.h"
#include "source_base/intarray.h"
#include "source_base/matrix.h"
#include "source_base/timer.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <torch/script.h>
#include <torch/torch.h>

namespace DeePKS_domain
{
//------------------------
// deepks_vdrpre.cpp
//------------------------

// This file contains 1 subroutine for calculating v_delta,
// cal_vdr_precalc : v_delta_r_precalc is used for training with v_delta_r label,
//                         which equals gevdm * v_delta_pdm,
//                         v_delta_pdm = overlap * overlap

// for deepks_v_delta = -1
// calculates v_delta_r_precalc

void prepare_phialpha_iRmat(const int nlocal,
                            const int R_size,
                            const DeePKS_Param& deepks_param,
                            const std::vector<hamilt::HContainer<double>*> phialpha,
                            const UnitCell& ucell,
                            const LCAO_Orbitals& orb,
                            const Parallel_Orbitals& pv,
                            const Grid_Driver& GridD,
                            torch::Tensor& overlap,
                            torch::Tensor& iRmat);

void cal_vdr_precalc(const int nlocal,
                     const int nat,
                     const int nks,
                     const int R_size,
                     const DeePKS_Param& deepks_param,
                     const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                     const std::vector<hamilt::HContainer<double>*> phialpha,
                     const std::vector<torch::Tensor> gevdm,
                     const UnitCell& ucell,
                     const LCAO_Orbitals& orb,
                     const Parallel_Orbitals& pv,
                     const Grid_Driver& GridD,
                     torch::Tensor& vdr_precalc);

int mapping_R(int R);
torch::Tensor mapping_R(const torch::Tensor& R_tensor);

template <typename T>
int get_R_size(const hamilt::HContainer<T>& hcontainer);

// For deepks_grad: generate <phialpha | H_R | phialpha> in Hartree.
// Shape: (inlmax, nm_max, nm_max).
template <typename TR>
void cal_phialpha_hamilt_proj(
    const int nlocal,
    const int nat,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const hamilt::HContainer<TR> &hR,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    torch::Tensor &dot_phialpha_hamilt);

// For deepks_grad: generate B^T B with B = flat(vdr_precalc).
// Shape: (nat * des_per_atom, nat * des_per_atom).
void cal_vdrpre_square(
    const int nlocal,
    const int nat,
    const int R_size,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const std::vector<torch::Tensor> &gevdm,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    torch::Tensor &vdrpre_square);
// Build M=A^T A and b=A^T DeltaH from Hartree Hamiltonian projections.
void cal_hr_label_precalc(
    const int nlocal,
    const int nat,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const std::vector<torch::Tensor> &gevdm,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const torch::Tensor &dot_phialpha_hamilt_target,
    const torch::Tensor &dot_phialpha_hamilt_base,
    torch::Tensor &metric,
    torch::Tensor &projection);

} // namespace DeePKS_domain
#endif
#endif