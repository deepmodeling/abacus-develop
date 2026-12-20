#ifndef DEEPKS_PAIR_H
#define DEEPKS_PAIR_H

#ifdef __MLALGO

#include "lcao_deepks.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <ostream>
#include <string>
#include <torch/torch.h>
#include <vector>

namespace DeePKS_domain
{
template <typename TK, typename TR>
void validate_pair_density(
    const std::vector<std::vector<TK>> &dmk,
    const hamilt::HContainer<TR> &sr,
    const Parallel_Blkcyclic &pv,
    const K_Vectors &kv,
    const double nelec);

struct PairLabelStep
{
    int electronic_step;
    int ionic_step;
    bool converged;
    bool after_scf;
    int exx_outer_step;
};

// Same-density Hamiltonian and force/stress operators for deepks_pair.
struct PairLabelSample
{
    torch::Tensor descriptor;
    std::vector<torch::Tensor> pdm;
    std::vector<torch::Tensor> descriptor_blocks;
    std::vector<torch::Tensor> gevdm;
    torch::Tensor metric;
    torch::Tensor projection;
};

struct ForceStressLabelOperators
{
    torch::Tensor force;
    torch::Tensor stress;
};

template <typename TK>
ForceStressLabelOperators build_force_stress_operators(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const LCAO_Deepks<TK> &ld,
    const std::vector<torch::Tensor> &gevdm,
    const bool force,
    const bool stress,
    const int rank);

// Save prepared metric/projection or direct correction (Hartree-derived units).
void write_pair_property(
    const std::string &property,
    const std::string &directory,
    const torch::Tensor &metric,
    const torch::Tensor &value,
    const bool gradient_labels,
    const int rank,
    std::ostream &ofs_running);

// Build raw M=A^T A and b=A^T DeltaH from same-density, Hartree projections.
template <typename TK, typename TR>
PairLabelSample build_pair_label_sample(
    const int nlocal,
    const int nat,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const module_dm::DensityMatrix<TK, double> &dm,
    LCAO_Deepks<TK> &ld,
    const torch::Tensor &dot_phialpha_hamilt_target,
    const torch::Tensor &dot_phialpha_hamilt_base,
    const bool gradient_labels);

} // namespace DeePKS_domain

#endif
#endif
