#ifndef EXX_LRI_EWALD_RANGE_H
#define EXX_LRI_EWALD_RANGE_H

// Check of the real-space range of the Ewald sums of the exchange term. The
// bare Coulomb blocks and the Gaussian blocks are subtracted in real space;
// the check measures the difference in the shells outside that range.

#include "ewald_tail_utils.h"

#include "source_hamilt/module_xc/exx_info.h"

#include <RI/global/Tensor.h>

#include <array>
#include <map>
#include <utility>
#include <vector>

// Only declarations are needed here; the definitions are in the source file.
class UnitCell;
class Numerical_Orbital_Lm;
template <typename Tdata>
class LRI_CV;
template <typename Tdata>
class Exx_Obj;

namespace ExxLriDetail
{
/// Bare Coulomb blocks of the given keys. Only pairs inside the range of the
/// bare auxiliary products are evaluated; the other blocks vanish.
template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> build_explicit_ewald_bare_coulomb(
    const UnitCell &ucell,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> &abfs,
    const std::vector<EwaldVqDetail::TailKey> &keys,
    LRI_CV<Tdata> &cv);

/// Reports the size of the bare-minus-Gaussian difference in the shells
/// outside the real-space range of the Ewald sums. period and list_As_Vs
/// define the range and the distribution of the real-space blocks, and
/// bare_coulomb holds the bare Coulomb blocks computed with it; it is not
/// changed. object holds the Ewald sums and their coefficients. The range is
/// not changed. The program stops when the check cannot be completed.
template <typename Tdata>
void check_ewald_realspace_tail(const Exx_Info_RI &info,
    const UnitCell &ucell,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> &abfs,
    const std::array<int, 3> &period,
    const std::pair<std::vector<int>, std::vector<std::vector<std::pair<int, std::array<int, 3>>>>> &list_As_Vs,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> &bare_coulomb,
    Exx_Obj<Tdata> &object);
} // namespace ExxLriDetail

#endif
