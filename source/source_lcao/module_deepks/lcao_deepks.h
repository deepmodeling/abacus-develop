#ifndef LCAO_DEEPKS_H
#define LCAO_DEEPKS_H

#include "source_base/matrix.h"

#include <vector>

#ifdef __MLALGO
#include <torch/types.h>
#endif

struct DeePKSForceStressLabels
{
#ifdef __MLALGO
    std::vector<ModuleBase::matrix> force;
    std::vector<ModuleBase::matrix> stress;
    torch::Tensor force_operator;
    torch::Tensor stress_operator;
    torch::Tensor force_metric;
    torch::Tensor stress_metric;
    torch::Tensor model_gradient;
#endif
};

#ifdef __MLALGO

#include "deepks_basic.h"
#include "deepks_param.h"
#include "deepks_vdelta.h"
#include "source_base/complexmatrix.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_estate/module_dm/dm_holder.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <memory>

#include <torch/script.h>
#include <torch/torch.h>

///
/// The LCAO_Deepks contains subroutines for implementation of the DeePKS method in atomic basis.
/// In essential, it is a machine-learned correction term to the XC potential
/// in the form of delta_V=|alpha> V(D) <alpha|, where D is a list of descriptors
/// The subroutines may be roughly grouped into 3 types
/// 1. generation of projected density matrices pdm=sum_i,occ <phi_i|alpha><alpha|phi_i>
///    and then descriptors D=eig(pdm)
///    as well as their gradients with regard to atomic position, gdmx = d/dX (pdm)
///    and grad_vx = d/dX (D)
/// 2. loading the model, which requires interfaces with libtorch
/// 3. applying the correction potential, delta_V, in Kohn-Sham Hamiltonian and calculation of energy, force, stress
///
/// For details of DeePKS method, you can refer to [DeePKS paper](https://pubs.acs.org/doi/10.1021/acs.jctc.0c00872).
///
///
// caoyu add 2021-03-29
// wenfei modified 2022-1-5
//
template <typename T>
class LCAO_Deepks
{

    //-------------------
    // public variables
    //-------------------
  public:
    ///(Unit: Ry) Correction energy provided by NN
    double E_delta = 0.0;
    ///(Unit: Ry)  \f$tr(\rho H_\delta), \rho = \sum_i{c_{i, \mu}c_{i,\nu}} \f$
    double e_delta_band = 0.0;

    /// Correction term to the Hamiltonian matrix: \f$\langle\phi|V_\delta|\phi\rangle\f$
    /// The first dimension is for k-points V_delta(k)
    std::vector<std::vector<T>> V_delta;

    // Paired nspin=1 samples: [0] base, [1] target; real-space H and energies are in Ry.
    module_dm::Setup_DM<T> pair_dm;
    std::unique_ptr<hamilt::HContainer<double>> pair_hr[2];
    double pair_energy[2] = {0.0, 0.0};
    // Completed force/stress samples; empty outside a converged force/stress evaluation.
    DeePKSForceStressLabels fs_labels;

    //-------------------
    // private variables
    //-------------------
    //  private:
  public:                      // change to public to reconstuct the code, 2024-07-22 by mohan
    DeePKS_Param deepks_param; // parameters for DeePKS

    bool init_pdm = false; // for DeePKS NSCF calculation, set init_pdm to skip the calculation of pdm in SCF iteration

    // deep neural network module that provides corrected Hamiltonian term and
    // related derivatives. Used in cal_edelta_gedm.
    torch::jit::script::Module model_deepks;

    // saves <phi(0)|alpha(R)> and its derivatives
    // index 0 for itself and index 1-3 for derivatives over x,y,z
    std::vector<hamilt::HContainer<double>*> phialpha;

    // density matrix in real space
    hamilt::HContainer<double>* dm_r = nullptr;

    // projected density matrix
    // [tot_Inl][2l+1][2l+1], here l is corresponding to inl;
    // [nat][nlm*nlm] for equivariant version
    std::vector<torch::Tensor> pdm;

    /// dE/dD, autograd from loaded model(E: Ry)
    double** gedm = nullptr; //[tot_Inl][(2l+1)*(2l+1)]

    // magnetization-channel (rho_up - rho_dn) counterparts, used only for nspin=2
    hamilt::HContainer<double>* dm_r_mag = nullptr;
    std::vector<torch::Tensor> pdm_mag;
    double** gedm_mag = nullptr;

    // functions for hr status: 1. get value; 2. set value;
    int get_hr_cal()
    {
        return this->hr_cal;
    }
    void set_hr_cal(bool cal)
    {
        this->hr_cal = cal;
    }

    //-------------------
    // lcao_deepks.cpp
    //-------------------

    // This file contains constructor and destructor of the class LCAO_deepks,
    // as well as subroutines for initializing and releasing relevant data structures

    // Other than the constructor and the destructor, it contains 3 types of subroutines:
    // 1. subroutines that are related to calculating descriptors:
    //   - init : allocates some arrays
    //   - init_index : records the index (inl)
    // 2. subroutines that are related to V_delta:
    //   - allocate_V_delta : allocates V_delta; if calculating force, it also allocates F_delta

  public:
    explicit LCAO_Deepks();
    ~LCAO_Deepks();

    /// Allocate memory and calculate the index of descriptor in all atoms.
    ///(only for descriptor part, not including scf)
    void init(const LCAO_Orbitals& orb,
              const int nat,
              const int ntype,
              const int nks,
              const Parallel_Orbitals& pv_in,
              std::vector<int> na,
              std::ofstream& ofs);

    /// Allocate memory for correction to Hamiltonian
    void allocate_V_delta(const int nat, const int nks = 1);

    /// Initialize the dm_r container
    void init_dmr(const UnitCell& ucell,
                  const LCAO_Orbitals& orb,
                  const Parallel_Orbitals& pv,
                  const Grid_Driver& GridD);

    //! a temporary interface for cal_e_delta_band
    void dpks_cal_e_delta_band(const std::vector<std::vector<T>>& dm, const int nks);

  private:
    // flag of HR status,
    // true : HR should be calculated
    // false : HR has been calculated
    bool hr_cal = true;

    // arrange index of descriptor in all atoms
    void init_index(const int ntype,
                    const int nat,
                    std::vector<int> na,
                    const int tot_inl,
                    const LCAO_Orbitals& orb,
                    std::ofstream& ofs);

    const Parallel_Orbitals* pv = nullptr;
};

#endif
#endif
