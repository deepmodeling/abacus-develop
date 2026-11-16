/**
 * @file upsi.h
 * @brief apply U_operator to the wave function of the previous step for new wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */

#ifndef UPSI_H
#define UPSI_H

#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_lcao/module_rt/kernels/cublasmp_context.h"

#include <complex>
#include <fstream>

class Parallel_Blkcyclic; // Defined in source/source_base/parallel_blkcyc.h

namespace ModuleBase
{
class DdlaContext;
}

namespace module_rt
{
#ifdef __MPI
/**
 *  @brief apply U_operator to the wave function of the previous step for new wave function
 *
 * @param[in] matrix_layout block-cyclic layout of the U/Hamiltonian matrices
 * @param[in] wfc_layout block-cyclic layout of the wavefunction
 * @param[in] nband number of bands
 * @param[in] nlocal number of orbitals
 * @param[in] U_operator operator of propagator
 * @param[in] psi_k_laststep psi of last step
 * @param[in] print_matirx print internal matrix or not
 * @param[out] psi_k psi of this step
 */
void upsi(const Parallel_Blkcyclic& matrix_layout,
          const Parallel_Blkcyclic& wfc_layout,
          const ModuleBase::DdlaContext* ddla,
          const int nband,
          const int nlocal,
          const std::complex<double>* U_operator,
          const std::complex<double>* psi_k_laststep,
          std::complex<double>* psi_k,
          std::ofstream& ofs_running,
          const int print_matrix);

void upsi_tensor(const Parallel_Blkcyclic& matrix_layout,
                 const Parallel_Blkcyclic& wfc_layout,
                 const int nband,
                 const int nlocal,
                 const ct::Tensor& U_operator,
                 const ct::Tensor& psi_k_laststep,
                 ct::Tensor& psi_k,
                 std::ofstream& ofs_running,
                 const int print_matrix,
                 CublasMpResources& cublas_res);

template <typename Device>
void upsi_tensor_lapack(const int nband,
                        const int nlocal,
                        const ct::Tensor& U_operator,
                        const ct::Tensor& psi_k_laststep,
                        ct::Tensor& psi_k,
                        std::ofstream& ofs_running,
                        const int print_matrix);

#endif // __MPI
} // namespace module_rt

#endif
