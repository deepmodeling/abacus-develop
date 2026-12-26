#ifndef READ_WFC_NAO_KVEC_H
#define READ_WFC_NAO_KVEC_H

#include "source_base/vector3.h"
#include <iosfwd>
#include <string>

namespace ModuleIO
{
// The file omits lat0. A change of lattice units multiplies every Cartesian
// k point by the same positive factor, even across spin channels.
struct KPointScale
{
    bool fitted = false;
    double value = 0.0;
};

bool check_kpoint(
    const ModuleBase::Vector3<double> &file,
    const ModuleBase::Vector3<double> &expected,
    const std::string &filename,
    const int ordinal,
    const bool binary,
    const bool strict,
    KPointScale &scale,
    std::ostream &errors);
} // namespace ModuleIO

#endif
