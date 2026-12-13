#ifndef RESTART_EXX_CSR_H
#define RESTART_EXX_CSR_H

#include "source_cell/unitcell.h"
#include "source_lcao/module_ri/ri_util.h"
#include "source_lcao/module_ri/abfs_vector3_order.h"

#include <RI/global/Tensor.h>
#include <map>

class Parallel_Orbitals;
class Parallel_Blkcyclic;

namespace ModuleIO
{
using TC = std::array<int, 3>;
using TAC = std::pair<int, TC>;

/// Build the EXX restart CSR file name: hrs{ispin+1}[g{istep+1}]_exx.csr
std::string exx_csr_filename(const int ispin, const bool numbered, const int istep);

/// read Hexxs in CSR format; also extracts E_exx from the description line
template <typename Tdata>
void read_Hexxs_csr(const std::string& file_dir,
                    const UnitCell& ucell,
                    const int nspin,
                    const int nbasis,
                    std::vector<std::map<int, std::map<TAC, RI::Tensor<Tdata>>>>& Hexxs,
                    double& eexx);

/// read Hexxs in cereal format
template <typename Tdata>
void read_Hexxs_cereal(const std::string& file_name,
                       std::vector<std::map<int, std::map<TAC, RI::Tensor<Tdata>>>>& Hexxs);

/// write Hexxs in CSR format; embeds E_exx in the description line
/// @param pv real 2D block-cyclic layout. Hexxs is replicated across ranks
///        (each rank holds the atom blocks it needs), so every matrix element
///        is written by the single rank that owns it; a rank-sum reduction then
///        reproduces the complete matrix without double counting.
template <typename Tdata>
void write_Hexxs_csr(const std::string& out_dir,
                     const UnitCell& ucell,
                     const std::vector<std::map<int, std::map<TAC, RI::Tensor<Tdata>>>>& Hexxs,
                     const double eexx,
                     const int precision,
                     const int istep,
                     const int out_app_flag,
                     const Parallel_Orbitals& pv);

/// calculate CSR sparse matrix from the global matrix stored with RI::Tensor
/// the return type is same as SR_sparse,  HR_sparse, etc.
/// @param layout 2D block-cyclic layout; elements not owned by this rank are
///        dropped so that an MPI rank-sum over all ranks yields each element
///        exactly once.
/// @param ispin spin component of Hexxs; used to map the spatial file
///        indices onto the full spinor indices of a non-collinear layout.
template <typename Tdata>
std::map<Abfs::Vector3_Order<int>, std::map<size_t, std::map<size_t, Tdata>>> calculate_RI_Tensor_sparse(
    const double& sparse_threshold,
    const std::map<int, std::map<TAC, RI::Tensor<Tdata>>>& Hexxs,
    const UnitCell& ucell,
    const Parallel_Blkcyclic& layout,
    const int ispin);
} // namespace ModuleIO

#endif // RESTART_EXX_CSR_H
