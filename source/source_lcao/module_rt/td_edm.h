#ifndef MODULE_RT_TD_EDM_H
#define MODULE_RT_TD_EDM_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix_block.h"
#include "source_base/parallel_blkcyc.h"

#include <memory>
#include <vector>

namespace module_rt
{
enum class EdmBackend { Distributed, TensorCPU, TensorGPU };

// One solver per force evaluation. All k-points use the same layout and scratch space.
class EdmSolver
{
  public:
    EdmSolver(const Parallel_Blkcyclic& layout, EdmBackend backend);
    ~EdmSolver();

    // Full X = S^-1 H P in local DMK order, valid until the next call.
    const ModuleBase::ComplexMatrix& cal_edm_k(const ModuleBase::MatrixBlock<std::complex<double>>& hk,
                                                const ModuleBase::MatrixBlock<std::complex<double>>& sk,
                                                std::complex<double>* dmk);

  private:
    struct TensorWorkspace;
    const Parallel_Blkcyclic& layout_;
    const EdmBackend backend_;
    ModuleBase::ComplexMatrix x_;
    std::unique_ptr<TensorWorkspace> dense_;
    std::vector<std::complex<double>> overlap_;
    std::vector<std::complex<double>> padding_;
    std::vector<int> pivots_;
};
} // namespace module_rt

#endif
