/**
 * @file middle_hamilt.h
 * @brief  compute H(t+dt/2)
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef MIDDLE_HAMILT_H
#define MIDDLE_HAMILT_H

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
 *  @brief compute H(t+dt/2)
 *
 * @param[in] layout block-cyclic matrix layout
 * @param[in] nband number of bands
 * @param[in] nlocal number of orbitals
 * @param[in] Htmp H(t+dt)
 * @param[in] H_laststep H(t)
 * @param[in] print_matirx print internal matrix or not
 * @param[out] Htmp H(t+dt/2)
 */
void half_Hmatrix(const Parallel_Blkcyclic& layout,
                  const ModuleBase::DdlaContext* ddla,
                  const int nband,
                  const int nlocal,
                  std::complex<double>* Htmp,
                  std::complex<double>* Stmp,
                  const std::complex<double>* H_laststep,
                  const std::complex<double>* S_laststep,
                  std::ofstream& ofs_running,
                  const int print_matrix);

void half_Hmatrix_tensor(const Parallel_Blkcyclic& layout,
                         const int nband,
                         const int nlocal,
                         ct::Tensor& Htmp,
                         ct::Tensor& Stmp,
                         const ct::Tensor& H_laststep,
                         const ct::Tensor& S_laststep,
                         std::ofstream& ofs_running,
                         const int print_matrix,
                         CublasMpResources& cublas_res);

template <typename Device>
void half_Hmatrix_tensor_lapack(const int nband,
                                const int nlocal,
                                ct::Tensor& Htmp,
                                ct::Tensor& Stmp,
                                const ct::Tensor& H_laststep,
                                const ct::Tensor& S_laststep,
                                std::ofstream& ofs_running,
                                const int print_matrix);

#endif // __MPI
} // namespace module_rt

#endif
