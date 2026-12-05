#include "integral_cell.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace pyabacus
{
void init_integral_cell(
    UnitCell &cell,
    std::vector<Atom> &atoms,
    std::size_t nat,
    const std::array<double, 9> &lattice)
{
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(
        lattice[0], lattice[1], lattice[2], lattice[3], lattice[4], lattice[5], lattice[6], lattice[7], lattice[8]);
    cell.omega = std::abs(cell.latvec.Det());
    if (!std::isfinite(cell.omega) || cell.omega == 0)
    {
        throw std::invalid_argument("lattice must be finite and nonsingular");
    }
    cell.a1 = {lattice[0], lattice[1], lattice[2]};
    cell.a2 = {lattice[3], lattice[4], lattice[5]};
    cell.a3 = {lattice[6], lattice[7], lattice[8]};
    cell.ntype = static_cast<int>(atoms.size());
    cell.nat = static_cast<int>(nat);
    cell.atoms = atoms.data();
}

ModuleBase::Vector3<int> lattice_image(const ModuleBase::Vector3<double> &fractional)
{
    ModuleBase::Vector3<int> image;
    for (int axis = 0; axis < 3; ++axis)
    {
        const double shift = std::floor(fractional[axis]);
        if (!std::isfinite(shift) || std::abs(shift) > std::numeric_limits<int>::max() / 4)
        {
            throw std::invalid_argument("atom translation outside the native integer indexing range");
        }
        image[axis] = static_cast<int>(shift);
    }
    return image;
}

ModuleBase::Vector3<int> input_translation(
    const ModuleBase::Vector3<int> &native_translation, const ModuleBase::Vector3<int> &bra_image,
    const ModuleBase::Vector3<int> &ket_image)
{
    return native_translation + bra_image - ket_image;
}
} // namespace pyabacus
