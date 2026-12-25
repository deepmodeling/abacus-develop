#ifndef ABACUS_RIRS_VIRTUAL_BANDS_H
#define ABACUS_RIRS_VIRTUAL_BANDS_H

#ifdef __CUDA
#include "source_estate/elecstate.h"
#include "source_lcao/setup_exx.h"
#include "source_psi/psi.h"

namespace rirs
{
template <typename T>
void write_virtual_bands(const Exx_NAO<T>& exchange, const Exx_Info& info, const K_Vectors& kv,
                         const Parallel_Orbitals& pv, const elecstate::ElecState& state, const psi::Psi<T>* orbitals);
}
#endif
#endif
