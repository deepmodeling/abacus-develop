#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_DM_TRANS_DM_TRANS_H
#define ABACUS_SOURCE_LCAO_MODULE_LR_DM_TRANS_DM_TRANS_H

// use tensor or basematrix in the future
#include <ATen/core/tensor.h>
#include "source_psi/psi.h"
#include "source_lcao/module_lr/utils/mo_type.h"
#include <vector>
#ifdef __MPI
#include "source_base/parallel_blkcyc.h"
namespace ModuleBase
{
class DdlaContext;
}
#endif
namespace LR
{

#ifdef __MPI
/// @brief calculate the 2d-block transition density matrix in AO basis using p?gemm
/// \f[ \tilde{\rho}_{\mu_j\mu_b}=\sum_{jb}c_{j,\mu_j}X_{jb}c^*_{b,\mu_b} \f]
/// @param ddla LibDDLA handle bound to the grid of px/pc/pmat, or null for ScaLAPACK
    template<typename T>
    std::vector<container::Tensor> cal_dm_trans_pblas(
        const ModuleBase::DdlaContext* ddla,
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
