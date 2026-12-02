#include "dfpt_qstar.h"

#include "dfpt_response_mesh.h"

#include <cmath>

namespace ModuleDFPT
{
namespace
{
bool equivalent(const ModuleBase::Vector3<double> &first, const ModuleBase::Vector3<double> &second)
{
    for (int direction = 0; direction < 3; ++direction)
    {
        const double difference = first[direction] - second[direction];
        if (!std::isfinite(difference) || std::abs(difference - std::round(difference)) > 1e-8)
        {
            return false;
        }
    }
    return true;
}

int find_image(const std::vector<ModuleBase::Vector3<double>> &points, const ModuleBase::Vector3<double> &value)
{
    const int size = static_cast<int>(points.size());
    for (int point = 0; point < size; ++point)
    {
        if (equivalent(points[point], value))
        {
            return point;
        }
    }
    return -1;
}
} // namespace

QStarPlan make_q_star_plan(const QStarGeometry &geometry, bool include_time_reversal)
{
    const int nq = static_cast<int>(geometry.qpoints.size());
    QStarPlan full;
    full.images.resize(nq);
    for (int point = 0; point < nq; ++point)
    {
        full.images[point].source = point;
        full.representatives.push_back(point);
        const int first = find_image(geometry.qpoints, geometry.qpoints[point]);
        if (first != point)
        {
            full.fallback_reason = "duplicate or invalid physical q point";
        }
    }
    if (!full.fallback_reason.empty())
    {
        return full;
    }
    if (nq == 0 || geometry.kpoints.empty() || geometry.fft_grid[0] <= 0 || geometry.fft_grid[1] <= 0 ||
        geometry.fft_grid[2] <= 0 || !std::isfinite(geometry.valence_response_cutoff) ||
        geometry.valence_response_cutoff <= 0)
    {
        full.fallback_reason = "missing q/k mesh or FFT grid";
        return full;
    }
    // The dual-lattice row lengths bound every component of G+q in the
    // physical response sphere. Requiring its enclosing integer box to
    // fit prevents a rotation from hiding missing support through FFT
    // modulo aliasing. Conservative failures keep independent solves.
    const ModuleBase::Vector3<double> rows[3] = {{geometry.lattice.e11, geometry.lattice.e12, geometry.lattice.e13},
        {geometry.lattice.e21, geometry.lattice.e22, geometry.lattice.e23},
        {geometry.lattice.e31, geometry.lattice.e32, geometry.lattice.e33}};
    for (const ModuleBase::Vector3<double> &point : geometry.qpoints)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            const double extent = std::sqrt(geometry.valence_response_cutoff * rows[direction].norm2());
            const double lower = std::ceil(-extent - point[direction] - 1e-10);
            const double upper = std::floor(extent - point[direction] + 1e-10);
            const int signed_lower = -(geometry.fft_grid[direction] - 1) / 2;
            const int signed_upper = geometry.fft_grid[direction] / 2;
            if (!std::isfinite(extent) || lower < signed_lower || upper > signed_upper)
            {
                full.fallback_reason = "q-star response support may exceed the signed FFT grid";
                return full;
            }
        }
    }
    const ModuleBase::Vector3<double> zero;
    const std::vector<QModeOp> ops =
        build_q_mode_images(geometry.space_group, geometry.positions, zero, include_time_reversal);
    if (ops.empty())
    {
        full.fallback_reason = "invalid q-star atom-action table";
        return full;
    }
    const bool mesh_closed = response_mesh_closed(ops, geometry.kpoints, geometry.fft_grid);
    if (!mesh_closed)
    {
        full.fallback_reason = "q-star k mesh or FFT grid is not closed";
        return full;
    }
    for (const ModuleBase::Vector3<double> &point : geometry.qpoints)
    {
        for (const QModeOp &op : ops)
        {
            const double sign = op.conjugate ? -1.0 : 1.0;
            const ModuleBase::Vector3<double> rotated = point * op.spatial.kg;
            const ModuleBase::Vector3<double> target = rotated * sign;
            if (find_image(geometry.qpoints, target) < 0)
            {
                full.fallback_reason = "q mesh is not closed under the q-star group";
                return full;
            }
        }
    }
    QStarPlan plan;
    plan.images.resize(nq);
    for (int source = 0; source < nq; ++source)
    {
        if (plan.images[source].source >= 0)
        {
            continue;
        }
        plan.images[source].source = source;
        plan.representatives.push_back(source);
        // Prefer a spatial map when both branches reach the same target.
        const int branches = include_time_reversal ? 2 : 1;
        for (int branch = 0; branch < branches; ++branch)
        {
            const bool conjugate = branch == 1;
            for (const QModeOp &op : ops)
            {
                if (op.conjugate != conjugate)
                {
                    continue;
                }
                const double sign = conjugate ? -1.0 : 1.0;
                const ModuleBase::Vector3<double> rotated = geometry.qpoints[source] * op.spatial.kg;
                const ModuleBase::Vector3<double> target_q = rotated * sign;
                const int target = find_image(geometry.qpoints, target_q);
                if (target < 0)
                {
                    full.fallback_reason = "q mesh is not closed under the q-star group";
                    return full;
                }
                if (plan.images[target].source >= 0)
                {
                    if (plan.images[target].source != source)
                    {
                        full.fallback_reason = "q-star operations do not form disjoint orbits";
                        return full;
                    }
                    continue;
                }
                QModeOp image;
                const bool valid = build_q_mode_image(
                    op.spatial, geometry.positions, geometry.qpoints[source], geometry.qpoints[target], conjugate,
                    image);
                if (!valid)
                {
                    full.fallback_reason = "invalid source-q to target-q action";
                    return full;
                }
                plan.images[target].source = source;
                plan.images[target].operation = image;
            }
        }
    }
    return plan;
}

void reconstruct_q_star_matrix(const QStarImage &image, ModuleBase::ComplexMatrix &matrix)
{
    const std::vector<QModeOp> single = {image.operation};
    reconstruct_q_matrix(single, matrix);
}
} // namespace ModuleDFPT
