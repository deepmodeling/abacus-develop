#include "dfpt_response_mesh.h"

#include "source_base/tool_quit.h"

#include <array>
#include <cmath>
#include <map>

namespace ModuleDFPT
{
namespace
{
bool integer(double value) { return std::isfinite(value) && std::abs(value - std::round(value)) < 1e-8; }

ModuleBase::Vector3<double> wrap(const ModuleBase::Vector3<double> &value)
{
    ModuleBase::Vector3<double> result = value;
    for (int i = 0; i < 3; ++i)
    {
        result[i] -= std::floor(result[i] + 1e-9);
    }
    return result;
}

} // namespace

bool response_mesh_closed(
    const std::vector<QModeOp> &ops, const std::vector<ModuleBase::Vector3<double>> &full_mesh,
    const int (&fft_grid)[3])
{
    for (const QModeOp &op : ops)
    {
        const ModuleBase::Matrix3 direct = op.spatial.kg.Inverse().Transpose();
        const double rotation[3][3] = {{direct.e11, direct.e12, direct.e13}, {direct.e21, direct.e22, direct.e23},
            {direct.e31, direct.e32, direct.e33}};
        for (int j = 0; j < 3; ++j)
        {
            const bool translation_fits = integer(fft_grid[j] * op.spatial.gtrans_frac[j]);
            if (!translation_fits)
            {
                return false;
            }
            for (int i = 0; i < 3; ++i)
            {
                const double scale = rotation[i][j] * fft_grid[j] / fft_grid[i];
                if (!integer(scale))
                {
                    return false;
                }
            }
        }
        for (const ModuleBase::Vector3<double> &point : full_mesh)
        {
            const double sign = op.conjugate ? -1.0 : 1.0;
            const ModuleBase::Vector3<double> spatial_image = point * op.spatial.kg;
            const ModuleBase::Vector3<double> rotated = spatial_image * sign;
            bool found = false;
            for (const ModuleBase::Vector3<double> &candidate : full_mesh)
            {
                const ModuleBase::Vector3<double> difference = rotated - candidate;
                if (integer(difference.x) && integer(difference.y) && integer(difference.z))
                {
                    found = true;
                    break;
                }
            }
            if (!found)
            {
                return false;
            }
        }
    }
    return true;
}

QResponsePlan make_q_response_plan(const QResponseGeometry &geometry, bool include_time_reversal)
{
    QResponsePlan plan;
    plan.full_mesh_size = static_cast<int>(geometry.full_mesh.size());
    for (const ModuleBase::Vector3<double> &point : geometry.full_mesh)
    {
        KQPair pair;
        pair.k_frac = point;
        const ModuleBase::Vector3<double> shifted = point + geometry.q;
        pair.kq_frac = wrap(shifted);
        pair.orbit_size = 1;
        plan.pairs.push_back(pair);
    }
    std::vector<QModeOp> ops =
        build_q_mode_images(geometry.space_group, geometry.positions, geometry.q, include_time_reversal);
    if (ops.empty())
    {
        plan.fallback_reason = "no valid finite-q mode-action table";
        return plan;
    }
    if (ops.size() == 1)
    {
        plan.fallback_reason = "trivial finite-q little group";
        return plan;
    }
    if (!response_mesh_closed(ops, geometry.full_mesh, geometry.fft_grid))
    {
        plan.fallback_reason = "k mesh or FFT grid is not closed under the little group";
        return plan;
    }
    typedef std::array<int, 3> Key;
    std::map<Key, int> rho_index;
    const int nrho = static_cast<int>(geometry.rho_millers.size());
    for (int ig = 0; ig < nrho; ++ig)
    {
        const ModuleBase::Vector3<int> &m = geometry.rho_millers[ig];
        const Key key = {{m.x, m.y, m.z}};
        rho_index[key] = ig;
    }
    const ModuleBase::Matrix3 reciprocal = geometry.lattice.Inverse().Transpose();
    const ModuleBase::Vector3<double> rows[3] = {{geometry.lattice.e11, geometry.lattice.e12, geometry.lattice.e13},
        {geometry.lattice.e21, geometry.lattice.e22, geometry.lattice.e23},
        {geometry.lattice.e31, geometry.lattice.e32, geometry.lattice.e33}};
    int bounds[3];
    for (int i = 0; i < 3; ++i)
    {
        bounds[i] = static_cast<int>(std::ceil(
                        std::sqrt(geometry.valence_response_cutoff * rows[i].norm2()) + std::abs(geometry.q[i]))) +
                    1;
    }
    std::vector<ModuleBase::Vector3<int>> support;
    std::vector<int> active;
    for (int x = -bounds[0]; x <= bounds[0]; ++x)
    {
        for (int y = -bounds[1]; y <= bounds[1]; ++y)
        {
            for (int z = -bounds[2]; z <= bounds[2]; ++z)
            {
                const ModuleBase::Vector3<double> m(x, y, z);
                const ModuleBase::Vector3<double> wave = (m + geometry.q) * reciprocal;
                if (wave.norm2() > geometry.valence_response_cutoff * (1.0 + 1e-12))
                {
                    continue;
                }
                const Key key = {{x, y, z}};
                const std::map<Key, int>::const_iterator found = rho_index.find(key);
                if (found == rho_index.end())
                {
                    plan.fallback_reason = "rho basis cannot carry the closed q-shifted valence support";
                    return plan;
                }
                support.push_back(ModuleBase::Vector3<int>(x, y, z));
                active.push_back(found->second);
            }
        }
    }
    const bool closed = build_q_harmonic_maps(ops, geometry.q, support);
    if (!closed)
    {
        plan.fallback_reason = "q-shifted harmonic support is not a permutation";
        return plan;
    }
    std::vector<ModuleBase::Matrix3> direct;
    const ModuleBase::Matrix3 inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    for (const QModeOp &op : ops)
    {
        const ModuleBase::Matrix3 inverse = op.spatial.kg.Inverse();
        const ModuleBase::Matrix3 direct_rotation = inverse.Transpose();
        const ModuleBase::Matrix3 k_rotation = op.conjugate ? inversion * direct_rotation : direct_rotation;
        direct.push_back(k_rotation);
    }
    const int nops = static_cast<int>(direct.size());
    plan.pairs = kq_pair_reps(geometry.lattice, direct.data(), nops, geometry.q, geometry.full_mesh);
    plan.ops = ops;
    plan.active_rho_indices = active;
    return plan;
}

void project_q_response(
    const std::vector<std::vector<std::complex<double>>> &input, const QResponsePlan &plan,
    std::vector<std::vector<std::complex<double>>> &output)
{
    if (plan.ops.empty())
    {
        output = input;
        return;
    }
    const int size = static_cast<int>(plan.active_rho_indices.size());
    std::vector<std::vector<std::complex<double>>> active(input.size(), std::vector<std::complex<double>>(size));
    double total = 0.0;
    double retained = 0.0;
    for (size_t mode = 0; mode < input.size(); ++mode)
    {
        for (const std::complex<double> &value : input[mode])
        {
            total += std::norm(value);
        }
        for (int ig = 0; ig < size; ++ig)
        {
            active[mode][ig] = input[mode][plan.active_rho_indices[ig]];
            retained += std::norm(active[mode][ig]);
        }
    }
    if (!std::isfinite(total) || total - retained > 1e-12 * total + 1e-28)
    {
        ModuleBase::WARNING_QUIT("project_q_response", "response has physical weight outside the closed support");
    }
    std::vector<std::vector<std::complex<double>>> projected;
    project_q_drho_modes(active, plan.ops, projected);
    const std::vector<std::complex<double>> zero(input[0].size());
    output.assign(input.size(), zero);
    for (size_t mode = 0; mode < input.size(); ++mode)
    {
        for (int ig = 0; ig < size; ++ig)
        {
            output[mode][plan.active_rho_indices[ig]] = projected[mode][ig];
        }
    }
}
} // namespace ModuleDFPT
