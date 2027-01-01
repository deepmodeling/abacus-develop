#ifndef CELL_GEOMETRY_H
#define CELL_GEOMETRY_H

#include "source_base/vector3.h"

#include <array>
#include <vector>

namespace ModuleBase
{
class Matrix3;
}

namespace ModuleSymmetry
{
class Symmetry;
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

/// Place each fold at the midpoint of the largest periodic gap in the ionic projections.
/// Requires a validated cell and at least one ion. Exact ties use the first gap
/// in order of increasing wrapped end coordinate, independently of atom order.
void set_mol_center(const std::vector<ModuleBase::Vector3<double>>& positions, OrthogonalCell& cell);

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

/// Check unitary, antiunitary and primitive translations in lattice coordinates.
/// Reversing the open axis is allowed. Preserving its sign requires an
/// integral translation along it.
bool slab_symmetry_valid(const ModuleSymmetry::Symmetry& symmetry, int open_axis);

/// Shortest occupied arc in Bohr and its midpoint wrapped into [0, length).
struct IonicArc
{
    double span;
    double midpoint;
    bool tied;
};

/// Remove the largest gap between projections on a unit axis. Empty input
/// returns a zero arc. Ties select the first gap by wrapped end coordinate.
IonicArc ionic_arc(const std::vector<ModuleBase::Vector3<double>>& positions,
                   const ModuleBase::Vector3<double>& axis,
                   double length);

/// Normal displacement in [-L/2, L/2); requires a validated cell and position.
double relative_coordinate(const ModuleBase::Vector3<double>& position, const SlabCell& cell);

/// Apply the same gap-midpoint rule as set_mol_center along the slab normal.
void set_slab_center(const std::vector<ModuleBase::Vector3<double>>& positions, SlabCell& cell);

} // namespace unitcell

#endif
