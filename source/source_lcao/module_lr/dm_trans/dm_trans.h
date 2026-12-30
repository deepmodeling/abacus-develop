#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_DM_TRANS_DM_TRANS_H
#define ABACUS_SOURCE_LCAO_MODULE_LR_DM_TRANS_DM_TRANS_H

// use tensor or basematrix in the future
#include <ATen/core/tensor.h>
#include "source_psi/psi.h"
#include "source_lcao/module_lr/utils/mo_type.h"
#include <vector>
#ifdef __MPI
#include "source_base/parallel_blkcyc.h"
#endif
namespace LR
{

#ifdef __MPI
/// @brief calculate the 2d-block transition density matrix in AO basis using p?gemm
/// For the default VO block and unit prefactor,
/// \f[ P^X = C_v X C_o^\dagger,\qquad P^X_{\mu\nu}=\sum_{bj} C_{\mu b} X_{bj} C_{\nu j}^* \f]
    template<typename T>
    std::vector<container::Tensor> cal_dm_trans_pblas(
        const T* const X_istate,
        const Parallel_Blkcyclic& px,
        const psi::Psi<T>& c,
        const Parallel_Blkcyclic& pc,
        const int naos,
        const int nocc,
        const int nvirt,
        const Parallel_Blkcyclic& pmat,
        const T factor = (T)1.0,
        const LR_Util::MO_TYPE type = LR_Util::MO_TYPE::VO);
#endif

    /// @brief calculate the 2d-block transition density matrix in AO basis using ?gemm
    template<typename T>
    std::vector<container::Tensor> cal_dm_trans_blas(
        const T* const X_istate,
        const psi::Psi<T>& c,
        const int& nocc, const int& nvirt,
        const T factor = (T)1.0,
        const LR_Util::MO_TYPE type = LR_Util::MO_TYPE::VO);

    // for test
    /// @brief calculate the 2d-block transition density matrix in AO basis using for loop (for test)
    template<typename T>
    std::vector<container::Tensor> cal_dm_trans_forloop_serial(
        const T* const X_istate,
        const psi::Psi<T>& c,
        const int& nocc, const int& nvirt,
        const T factor = (T)1.0,
        const LR_Util::MO_TYPE type = LR_Util::MO_TYPE::VO);
}

#endif // ABACUS_SOURCE_LCAO_MODULE_LR_DM_TRANS_DM_TRANS_H
