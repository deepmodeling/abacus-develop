#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_AO_TO_MO_TRANSFORMER_AO_TO_MO_H
#define ABACUS_SOURCE_LCAO_MODULE_LR_AO_TO_MO_TRANSFORMER_AO_TO_MO_H

#include <ATen/core/tensor.h>
#include "source_psi/psi.h"
#include "source_lcao/module_lr/utils/mo_type.h"
#include <vector>
#include <cassert>
#ifdef __MPI
#include "source_base/parallel_blkcyc.h"
namespace ModuleBase
{
class DdlaContext;
}
#endif
namespace LR
{
    // type selects occupied/virtual MO blocks; factor scales the transformed matrix.
    // add_on selects accumulation into mat_mo instead of overwriting it.
    template<typename T>
    void ao_to_mo_forloop_serial(
        const std::vector<container::Tensor>& mat_ao,
        const psi::Psi<T>& coeff,
        const int& nocc,
        const int& nvirt,
        T* const mat_mo,
        const LR_Util::MO_TYPE type,
        const T factor);
    template<typename T>
    void ao_to_mo_blas(
        const std::vector<container::Tensor>& mat_ao,
        const psi::Psi<T>& coeff,
        const int& nocc,
        const int& nvirt,
        T* const mat_mo,
        const bool add_on,
        const LR_Util::MO_TYPE type,
        const T factor);
#ifdef __MPI
    template<typename T>
    void ao_to_mo_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& mat_ao,
        const Parallel_Blkcyclic& pmat_ao,
        const psi::Psi<T>& coeff,
        const Parallel_Blkcyclic& pcoeff,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        const Parallel_Blkcyclic& pmat_mo,
        T* const mat_mo,
        const bool add_on,
        const LR_Util::MO_TYPE type,
        const T factor);
#endif
}

#endif // ABACUS_SOURCE_LCAO_MODULE_LR_AO_TO_MO_TRANSFORMER_AO_TO_MO_H
