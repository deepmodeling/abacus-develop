#ifndef LCAO_DEEPKS_IO_H
#define LCAO_DEEPKS_IO_H

#ifdef __MLALGO

#include "deepks_param.h"
#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_base/tool_title.h"

#include <ostream>
#include <string>
#include <torch/script.h>
#include <torch/torch.h>
#include <vector>

namespace LCAO_deepks_io
{

/// This file contains subroutines that contains interface with libnpy
/// since many arrays must be saved in numpy format
/// It also contains subroutines for printing density matrices
/// which is used in unit tests

/// There are 2 subroutines for printing and loading .npy file:
/// 1. print_dm : print density matrices
/// 2. load_npy_gedm : load gedm from .npy file

/// others print quantities in .npy format

/// 1. save_npy_d : descriptor -> deepks_dm_eig.npy
/// 2. save_npy_e : energy
/// 3. save_npy_h : Hamiltonian
/// 4. save_matrix2npy : ModuleBase::matrix -> .npy, for force, stress and orbital
/// 5. save_tensor2npy : torch::Tensor -> .npy, for precalculation variables

/// Ry2Hartree : convert Ry to Hartree, for energy, force, stress, orbital and Hamiltonian, which is consistent with
/// deepks-kit. Used in save_npy_e, save_npy_h and save_matrix2npy by default
constexpr double Ry2Hartree = 0.5;

// Select intermediate electronic samples and EXX checkpoints.
bool is_sample_due(
    const int electronic_step,
    const int exx_outer_step,
    const bool inner_converged,
    const int frequency_elec,
    const int frequency_exx);

// Return a filename stem; iter=-1 selects final or unfinished output.
std::string get_filename(
    const std::string &file_type,
    const std::string &directory,
    const int label_type,
    const int iter,
    const bool unfinished,
    const int exx_outer_step);

/// print density matrices
template <typename TK>
void print_dm(const int nks, const int nlocal, const int nrow, const std::vector<std::vector<TK>>& dm);

void load_npy_gedm(const int nat, const int des_per_atom, double** gedm, double& e_delta, const int rank);

// NPY writers accept filename stems and append .npy.
/// save descriptor
void save_npy_d(
    const int nat,
    const bool deepks_equiv,
    const DeePKS_Param &deepks_param,
    const std::string &dm_eig_file,
    const int rank,
    std::ostream &ofs_running,
    const std::vector<torch::Tensor> &descriptor,
    const std::vector<torch::Tensor> &descriptor_mag = {});

// save energy
void save_npy_e(
    const double &e, /**<[in] \f$E_{base}\f$ or \f$E_{tot}\f$, in Ry*/
    const std::string &e_file,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale = Ry2Hartree);

// save Hamiltonian
template <typename TK, typename TH>
void save_npy_h(
    const std::vector<TH> &hamilt,
    const std::string &h_file,
    const int nlocal,
    const int nks,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale = Ry2Hartree);

void save_matrix2npy(
    const std::string &file_name,
    const ModuleBase::matrix &matrix,
    const int rank,
    std::ostream &ofs_running,
    const double &scale = 1.0,
    const char mode = 'N',
    const double unit_scale = Ry2Hartree);

template <typename T>
void save_tensor2npy(
    const std::string &file_name,
    const torch::Tensor &tensor,
    const int rank,
    std::ostream &ofs_running);
}; // namespace LCAO_deepks_io

#endif
#endif
