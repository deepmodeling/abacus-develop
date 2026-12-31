#ifndef EDM_TDDFT_H
#define EDM_TDDFT_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix_block.h"
#include "source_base/parallel_blkcyc.h"

namespace module_dm
{
// Full is X = S^-1 H P in DMK storage order, including for non-Hermitian hybrid H.
// Hermitian is (X + X^H)/2 for the conventional two-centre force/stress operator.
enum class EdmForm { Full, Hermitian };

void edm_tddft(const Parallel_Blkcyclic& layout,
              const ModuleBase::MatrixBlock<std::complex<double>>& h_mat,
              const ModuleBase::MatrixBlock<std::complex<double>>& s_mat,
              std::complex<double>* dmk,
              ModuleBase::ComplexMatrix& edmk,
              EdmForm form);

// The tensor kernel serves the conventional Hermitian EDM path.
template <typename Device>
void edm_tddft_lapack(const Parallel_Blkcyclic& layout,
                     const ModuleBase::MatrixBlock<std::complex<double>>& h_mat,
                     const ModuleBase::MatrixBlock<std::complex<double>>& s_mat,
                     std::complex<double>* dmk,
                     ModuleBase::ComplexMatrix& edmk);
} // namespace module_dm
#endif // EDM_TDDFT_H
