/**
 * @file evolve_psi.h
 * @brief evolve the wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef ELEC_PSI_H
#define ELEC_PSI_H

#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_hamilt/hamilt.h"
#include "source_lcao/module_rt/band_energy.h"
#include "source_lcao/module_rt/kernels/cublasmp_context.h"

class Parallel_Blkcyclic; // Defined in source/source_base/parallel_blkcyc.h

namespace ModuleBase
{
class DdlaContext;
}

namespace module_rt
{
class ResidentPropagation;

/**
 * @brief evolve psi of one k-point by one electronic step
 *
 * Without a LibDDLA handle (ddla nullptr) the step runs on ScaLAPACK. With a
 * handle and print_matrix 0 the whole step runs in the handle's memory
 * (ResidentPropagation::evolve); resident keeps the matrices of k-point ik
 * between steps, or nullptr keeps nothing.
 */
void evolve_psi(const int nband,
                const int nlocal,
                const Parallel_Blkcyclic& matrix_layout,
                const Parallel_Blkcyclic& wfc_layout,
                const Parallel_Blkcyclic& mo_repr_layout,
                hamilt::Hamilt<std::complex<double>>* p_hamilt,
                std::complex<double>* psi_k,
                std::complex<double>* psi_k_laststep,
                std::complex<double>* H_laststep,
                std::complex<double>* S_laststep,
                std::complex<double>* P_k,
                const bool use_td_moving_gauge,
                double* ekb,
                int propagator,
                const ModuleBase::DdlaContext* ddla,
                std::ofstream& ofs_running,
                const int print_matrix,
                const EijOutputInfo& output_info,
                ResidentPropagation* resident = nullptr,
                const int ik = 0);

template <typename Device>
void evolve_psi_tensor(const int nband,
                       const int nlocal,
                       const Parallel_Blkcyclic& matrix_layout,
                       const Parallel_Blkcyclic& wfc_layout,
                       const Parallel_Blkcyclic& mo_repr_layout,
                       hamilt::Hamilt<std::complex<double>>* p_hamilt,
                       ct::Tensor& psi_k,
                       ct::Tensor& psi_k_laststep,
                       ct::Tensor& H_laststep,
                       ct::Tensor& S_laststep,
                       ct::Tensor& ekb,
                       int propagator,
                       std::ofstream& ofs_running,
                       const int print_matrix,
                       const bool use_lapack,
                       CublasMpResources& cublas_res,
                       const EijOutputInfo& output_info);
} // namespace module_rt

#endif
