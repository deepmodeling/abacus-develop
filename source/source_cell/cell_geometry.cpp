#include "cell_geometry.h"

#include "source_base/matrix3.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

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
CenterStatus center_on_axis(const std::vector<ModuleBase::Vector3<double>>& positions,
                            const std::vector<double>& weights,
                            const ModuleBase::Vector3<double>& axis,
                            const double length,
                            double& origin)
{
    std::vector<std::pair<double, double>> ions;
    ions.reserve(positions.size());
    for (std::size_t index = 0; index < positions.size(); ++index)
    {
        const double projection = positions[index] * axis;
        const double image = projection / length;
        const double coordinate = projection - length * std::floor(image);
        ions.emplace_back(coordinate, weights[index]);
    }
    std::sort(ions.begin(), ions.end());

    // Include the gap across the periodic boundary in the search.
    std::size_t first = 0;
    double largest_gap = length - (ions.back().first - ions.front().first);
    double second_gap = 0.0;
    for (std::size_t index = 1; index < ions.size(); ++index)
    {
        const double gap = ions[index].first - ions[index - 1].first;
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

    // Allow for roundoff from wrapping projections and subtracting gap endpoints.
    const double gap_tolerance = 16.0 * std::numeric_limits<double>::epsilon() * length;
    if (largest_gap - second_gap <= gap_tolerance)
    {
        return CenterStatus::ambiguous_gap;
    }

    const double start = ions[first].first;
    double total_weight = 0.0;
    double weighted_displacement = 0.0;
    for (std::size_t index = 0; index < ions.size(); ++index)
    {
        const double image = (index < first) ? length : 0.0;
        const double displacement = (ions[index].first - start) + image;
        weighted_displacement += ions[index].second * displacement;
        total_weight += ions[index].second;
    }
    const double center = weighted_displacement / total_weight;
    const double half_length = 0.5 * length;
    const double extent = length - largest_gap;
    // Both images of the fold must lie outside the occupied interval [0, extent].
    if (center - half_length >= 0.0 || center + half_length <= extent)
    {
        return CenterStatus::invalid_fold;
    }

    const double unwrapped = start + center;
    const double image = unwrapped / length;
    origin = unwrapped - length * std::floor(image);
    return CenterStatus::success;
}
} // namespace

CenterStatus set_mol_center(const std::vector<ModuleBase::Vector3<double>>& positions,
                            const std::vector<double>& weights,
                            OrthogonalCell& cell,
                            int& failed_axis)
{
    ModuleBase::Vector3<double> center;
    for (int index = 0; index < 3; ++index)
    {
        const ModuleBase::Vector3<double>& axis = cell.axes[index];
        const double length = cell.lengths[index];
        double projection = 0.0;
        const CenterStatus status = center_on_axis(positions, weights, axis, length, projection);
        if (status != CenterStatus::success)
        {
            failed_axis = index;
            return status;
        }
        center += axis * projection;
    }
    const ModuleBase::Vector3<double> displacement = relative_position(center, cell);
    cell.origin += displacement;
    return CenterStatus::success;
}

CenterStatus set_slab_center(const std::vector<ModuleBase::Vector3<double>>& positions,
                             const std::vector<double>& weights,
                             SlabCell& cell)
{
    return center_on_axis(positions, weights, cell.normal, cell.length, cell.origin);
}

} // namespace unitcell
