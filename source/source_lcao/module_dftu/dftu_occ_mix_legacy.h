#ifndef ABACUS_DFTU_OCC_MIX_LEGACY_H
#define ABACUS_DFTU_OCC_MIX_LEGACY_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"

#include <vector>

namespace DFTU_LCAO
{
namespace detail
{
// Original nested-matrix linear mixing, restricted to legacy dft_plus_u=2.
void mix_plain(
    std::vector<std::vector<std::vector<ModuleBase::matrix>>> &occ_mat,
    const std::vector<std::vector<std::vector<ModuleBase::matrix>>> &occ_mat_save,
    const UnitCell &cell,
    const std::vector<int> &l_channel,
    const int nspin,
    const double beta);
} // namespace detail
} // namespace DFTU_LCAO

#endif // ABACUS_DFTU_OCC_MIX_LEGACY_H
