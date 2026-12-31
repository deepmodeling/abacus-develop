#ifndef MODULE_RT_TD_EDM_H
#define MODULE_RT_TD_EDM_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix_block.h"
#include "source_base/parallel_blkcyc.h"

namespace module_rt
{
// Compute X = S^-1 H P in DMK storage order. H may be non-Hermitian.
enum class EdmBackend { Distributed, TensorCPU, TensorGPU };

void cal_edm_k(const Parallel_Blkcyclic& layout,
               const ModuleBase::MatrixBlock<std::complex<double>>& hk,
               const ModuleBase::MatrixBlock<std::complex<double>>& sk,
               std::complex<double>* dmk,
               ModuleBase::ComplexMatrix& x,
               EdmBackend backend);

// Conventional force/stress needs (X + X^H)/2 after the directed force has used X.
void hermitian_edm(const Parallel_Blkcyclic& layout, ModuleBase::ComplexMatrix& x);
} // namespace module_rt

#endif
