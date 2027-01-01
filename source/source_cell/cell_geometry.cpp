#include "cell_geometry.h"
#include "module_symmetry/symmetry.h"

#include "source_base/matrix3.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>

namespace unitcell
{

bool make_orthogonal_cell(const ModuleBase::Matrix3& lattice,
                          const double lattice_scale,
                          const double relative_tolerance,
                          OrthogonalCell& cell)
{
    const ModuleBase::Vector3<double> a(lattice.e11, lattice.e12, lattice.e13);
    const ModuleBase::Vector3<double> b(lattice.e21, lattice.e22, lattice.e23);
    const ModuleBase::Vector3<double> c(lattice.e31, lattice.e32, lattice.e33);
    const std::array<ModuleBase::Vector3<double>, 3> vectors = {{a, b, c}};
    for (int axis = 0; axis < 3; ++axis)
    {
        const ModuleBase::Vector3<double> physical_vector = vectors[axis] * lattice_scale;
        const double length = physical_vector.norm();
        cell.lengths[axis] = length;
        cell.axes[axis] = physical_vector / length;
    }
    const ModuleBase::Vector3<double> vector_sum = a + b + c;
    const double half_scale = 0.5 * lattice_scale;
    cell.origin = vector_sum * half_scale;
    for (int left = 0; left < 3; ++left)
    {
        for (int right = left + 1; right < 3; ++right)
        {
            const double projection = cell.axes[left] * cell.axes[right];
            if (std::abs(projection) > relative_tolerance)
            {
                return false;
            }
        }
    }
    return true;
}

ModuleBase::Vector3<double> relative_position(const ModuleBase::Vector3<double>& position,
                                             const OrthogonalCell& cell)
{
    const ModuleBase::Vector3<double> displacement = position - cell.origin;
    ModuleBase::Vector3<double> relative;
    for (int axis = 0; axis < 3; ++axis)
    {
        const double projection = displacement * cell.axes[axis];
        const double length = cell.lengths[axis];
        const double fractional_image = projection / length + 0.5;
        const double image = std::floor(fractional_image);
        const double wrapped = projection - length * image;
        relative += cell.axes[axis] * wrapped;
    }
    return relative;
}

bool make_slab_cell(const ModuleBase::Matrix3& lattice,
                    const double lattice_scale,
                    const int open_axis,
                    const double relative_tolerance,
                    SlabCell& cell)
{
    const ModuleBase::Vector3<double> a(lattice.e11, lattice.e12, lattice.e13);
    const ModuleBase::Vector3<double> b(lattice.e21, lattice.e22, lattice.e23);
    const ModuleBase::Vector3<double> c(lattice.e31, lattice.e32, lattice.e33);
    const std::array<ModuleBase::Vector3<double>, 3> vectors = {{a, b, c}};
    const int first_axis = (open_axis + 1) % 3;
    const int second_axis = (open_axis + 2) % 3;
    const ModuleBase::Vector3<double> open = vectors[open_axis] * lattice_scale;
    const ModuleBase::Vector3<double> first = vectors[first_axis] * lattice_scale;
    const ModuleBase::Vector3<double> second = vectors[second_axis] * lattice_scale;
    const double length = open.norm();
    const ModuleBase::Vector3<double> plane_normal = first ^ second;
    const double area = plane_normal.norm();
    const double orientation = (plane_normal * open < 0.0) ? -1.0 : 1.0;
    const double normal_scale = orientation / area;
    const ModuleBase::Vector3<double> normal = plane_normal * normal_scale;
    cell.normal = normal;
    cell.length = length;
    cell.area = area;
    cell.origin = 0.5 * length;
    const ModuleBase::Vector3<double> alignment = open ^ normal;
    return alignment.norm() <= relative_tolerance * length;
}

double relative_coordinate(const ModuleBase::Vector3<double>& position, const SlabCell& cell)
{
    const double displacement = position * cell.normal - cell.origin;
    const double image_coordinate = displacement / cell.length + 0.5;
    const double image = std::floor(image_coordinate);
    return displacement - cell.length * image;
}

namespace
{
bool slab_operation_valid(const ModuleBase::Matrix3& rotation,
                           const ModuleBase::Vector3<double>& translation,
                           const int axis)
{
    const double tolerance = 1.0e-6;
    const double entries[3][3] = {{rotation.e11, rotation.e12, rotation.e13},
                                  {rotation.e21, rotation.e22, rotation.e23},
                                  {rotation.e31, rotation.e32, rotation.e33}};
    const double translations[3] = {translation.x, translation.y, translation.z};
    for (int other = 0; other < 3; ++other)
    {
        if (other != axis && (std::abs(entries[axis][other]) > tolerance
                              || std::abs(entries[other][axis]) > tolerance))
        {
            return false;
        }
    }
    const double fraction = translations[axis] - std::round(translations[axis]);
    return entries[axis][axis] < 0.0 || std::abs(fraction) <= tolerance;
}

} // namespace

bool slab_symmetry_valid(const ModuleSymmetry::Symmetry& symmetry, const int axis)
{
    for (int operation = 0; operation < symmetry.nrotk; ++operation)
    {
        const bool valid = slab_operation_valid(symmetry.gmatrix[operation], symmetry.gtrans[operation], axis);
        if (!valid) { return false; }
    }
    for (int operation = 0; operation < symmetry.nrotk_anti; ++operation)
    {
        const bool valid = slab_operation_valid(symmetry.gmatrix_anti[operation], symmetry.gtrans_anti[operation], axis);
        if (!valid) { return false; }
    }
    const ModuleBase::Matrix3 identity;
    for (const ModuleBase::Vector3<double>& translation : symmetry.ptrans)
    {
        const bool valid = slab_operation_valid(identity, translation, axis);
        if (!valid) { return false; }
    }
    return true;
}

IonicArc ionic_arc(const std::vector<ModuleBase::Vector3<double>>& positions,
                   const ModuleBase::Vector3<double>& axis,
                   const double length)
{
    if (positions.empty())
    {
        return {0.0, 0.0, false};
    }
    std::vector<double> coordinates;
    coordinates.reserve(positions.size());
    for (const ModuleBase::Vector3<double>& position : positions)
    {
        const double projection = position * axis;
        const double image = projection / length;
        const double wrapped = projection - length * std::floor(image);
        coordinates.push_back(wrapped);
    }
    std::sort(coordinates.begin(), coordinates.end());

    // Include the gap across the periodic boundary. The first coordinate
    // after the selected gap starts the continuous ionic span.
    std::size_t first = 0;
    double largest_gap = length - (coordinates.back() - coordinates.front());
    double second_gap = 0.0;
    for (std::size_t index = 1; index < coordinates.size(); ++index)
    {
        const double gap = coordinates[index] - coordinates[index - 1];
        if (gap > largest_gap)
        {
            second_gap = largest_gap;
            largest_gap = gap;
            first = index;
        }
        else if (gap > second_gap)
        {
            second_gap = gap;
        }
    }

    // Allow for roundoff in the projections and interval endpoints.
    const double tolerance = 16.0 * std::numeric_limits<double>::epsilon() * length;
    const double span = length - largest_gap;
    const double center = coordinates[first] + 0.5 * span;
    const double image = center / length;
    return {span, center - length * std::floor(image), largest_gap - second_gap <= tolerance};
}

namespace
{
double center_on_axis(const std::vector<ModuleBase::Vector3<double>>& positions,
                      const ModuleBase::Vector3<double>& axis,
                      const double length)
{
    const IonicArc arc = ionic_arc(positions, axis, length);
    if (arc.tied)
    {
        static std::once_flag gap_warning;
        std::call_once(gap_warning, []() {
            ModuleBase::WARNING("PCC", "Several periodic ionic gaps have the same width within roundoff. "
                                       "The selected fold plane may depend on the cell origin. Check the vacuum size.");
        });
    }

    return arc.midpoint;
}
} // namespace

void set_mol_center(const std::vector<ModuleBase::Vector3<double>>& positions, OrthogonalCell& cell)
{
    ModuleBase::Vector3<double> center;
    for (int index = 0; index < 3; ++index)
    {
        const ModuleBase::Vector3<double>& axis = cell.axes[index];
        const double projection = center_on_axis(positions, axis, cell.lengths[index]);
        center += axis * projection;
    }
    cell.origin = center;
}

void set_slab_center(const std::vector<ModuleBase::Vector3<double>>& positions, SlabCell& cell)
{
    cell.origin = center_on_axis(positions, cell.normal, cell.length);
}

} // namespace unitcell
