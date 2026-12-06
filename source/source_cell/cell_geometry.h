#ifndef CELL_GEOMETRY_H
#define CELL_GEOMETRY_H

#include "source_base/vector3.h"

#include <array>
#include <vector>

namespace ModuleBase
{
class Matrix3;
}

namespace unitcell
{

/// Orthogonal cell in Cartesian coordinates; lengths and origin are in Bohr.
/// Construct with make_orthogonal_cell before using relative_position.
struct OrthogonalCell
{
    std::array<ModuleBase::Vector3<double>, 3> axes;
    std::array<double, 3> lengths;
    ModuleBase::Vector3<double> origin;
};

/// Accept rectangular cells, including rotated cells. Return false if the
/// lattice vectors are not mutually perpendicular within relative_tolerance.
bool make_orthogonal_cell(const ModuleBase::Matrix3& lattice,
                          double lattice_scale,
                          double relative_tolerance,
                          OrthogonalCell& cell);

/// Minimum-image displacement from origin, with projections in [-L/2, L/2).
/// Requires a cell constructed above and a finite Cartesian position.
ModuleBase::Vector3<double> relative_position(const ModuleBase::Vector3<double>& position,
                                             const OrthogonalCell& cell);

/// Set the mass-weighted origin after unwrapping at the largest periodic gap on each cell axis.
/// Return false if any fold plane half a period from the center is outside or on the edge of its gap.
/// Requires a validated orthogonal cell, at least one position, and one positive weight per position.
bool set_molecule_center(const std::vector<ModuleBase::Vector3<double>>& positions,
                         const std::vector<double>& weights,
                         OrthogonalCell& cell);

/// A periodic plane and its perpendicular open lattice vector, in Bohr.
/// The two in-plane lattice vectors need not be orthogonal.
struct SlabCell
{
    ModuleBase::Vector3<double> normal;
    double length = 0.0;
    double area = 0.0;
    double origin = 0.0;
};

/// Return false if the open lattice vector is not perpendicular to the
/// periodic plane within relative_tolerance.
bool make_slab_cell(const ModuleBase::Matrix3& lattice,
                    double lattice_scale,
                    int open_axis,
                    double relative_tolerance,
                    SlabCell& cell);

/// Normal displacement in [-L/2, L/2); requires a validated cell and position.
double relative_coordinate(const ModuleBase::Vector3<double>& position, const SlabCell& cell);

/// Set the mass-weighted origin after unwrapping the slab at its largest periodic gap.
/// Return false if the fold plane half a period from the center is outside or on the edge of that gap.
/// Requires a validated slab cell, at least one position, and one positive weight per position.
bool set_slab_center(const std::vector<ModuleBase::Vector3<double>>& positions,
                     const std::vector<double>& weights,
                     SlabCell& cell);

} // namespace unitcell

#endif
