#ifndef PYABACUS_INTEGRAL_CELL_H
#define PYABACUS_INTEGRAL_CELL_H

#include "source_base/vector3.h"
#include "source_cell/unitcell.h"

#include <array>
#include <cstddef>
#include <vector>

namespace pyabacus
{
// Set the row lattice in Bohr and attach one caller-owned Atom per native species.
// The atom vector must outlive the cell and retain its storage.
void init_integral_cell(
    UnitCell &cell,
    std::vector<Atom> &atoms,
    std::size_t nat,
    const std::array<double, 9> &lattice);

// Unit-cell image containing the supplied (unwrapped) fractional coordinates.
ModuleBase::Vector3<int> lattice_image(const ModuleBase::Vector3<double> &fractional);

// Express a native ket-minus-bra translation relative to the caller's original sites.
ModuleBase::Vector3<int> input_translation(
    const ModuleBase::Vector3<int> &native_translation, const ModuleBase::Vector3<int> &bra_image,
    const ModuleBase::Vector3<int> &ket_image);
} // namespace pyabacus

#endif
