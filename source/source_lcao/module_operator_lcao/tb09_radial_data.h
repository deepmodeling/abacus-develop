#ifndef ABACUS_TB09_RADIAL_DATA_H
#define ABACUS_TB09_RADIAL_DATA_H

#include "source_base/vector3.h"

#include <iosfwd>
#include <string>
#include <vector>

class Atom;
class UnitCell;

namespace ModulePW
{
class PW_Basis;
}

namespace hamilt
{
namespace tb09
{
struct ElementData;

std::string pseudo_path(const std::string &dir, const std::string &file);

ElementData read_element(
    const std::string &pseudo,
    const Atom &atom,
    const std::string &mode,
    std::ostream &log);

void add_core_tau(
    const UnitCell &cell,
    const ModulePW::PW_Basis &grid,
    const ModuleBase::Vector3<double> &center,
    const ElementData &element,
    std::vector<double> &field);
} // namespace tb09
} // namespace hamilt
#endif
