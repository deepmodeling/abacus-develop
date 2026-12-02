#include "dfpt_symm_q.h"

#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include <array>
#include <cmath>
#include <map>

namespace ModuleDFPT
{
namespace
{
bool integral(const ModuleBase::Vector3<double> &value)
{
    for (int direction = 0; direction < 3; ++direction)
    {
        if (!std::isfinite(value[direction]) || std::abs(value[direction] - std::round(value[direction])) > 1.0e-8)
        {
            return false;
        }
    }
    return true;
}

ModuleBase::Vector3<double> integer_image(const ModuleBase::Vector3<double> &value)
{
    const double x = std::round(value.x);
    const double y = std::round(value.y);
    const double z = std::round(value.z);
    return ModuleBase::Vector3<double>(x, y, z);
}
} // namespace

bool build_q_mode_image(
    const ModeOpImage &spatial,
    const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &source_q,
    const ModuleBase::Vector3<double> &target_q,
    bool conjugate,
    QModeOp &op)
{
    const int nat = static_cast<int>(positions_fractional.size());
    const double sign = conjugate ? -1.0 : 1.0;
    const ModuleBase::Vector3<double> rotated = source_q * spatial.kg;
    const ModuleBase::Vector3<double> shift = rotated * sign - target_q;
    if (nat == 0 || !integral(shift) || static_cast<int>(spatial.image_atom.size()) != nat)
    {
        return false;
    }
    QModeOp candidate;
    candidate.spatial = spatial;
    candidate.conjugate = conjugate;
    candidate.q_shift = integer_image(shift);
    candidate.density_mode_phase.resize(nat);
    const ModuleBase::Matrix3 direct = spatial.kg.Inverse().Transpose();
    std::vector<bool> seen(nat, false);
    for (int atom = 0; atom < nat; ++atom)
    {
        const int image = spatial.image_atom[atom];
        if (image < 0 || image >= nat || seen[image])
        {
            return false;
        }
        seen[image] = true;
        const ModuleBase::Vector3<double> translation =
            positions_fractional[atom] * direct + spatial.gtrans_frac - positions_fractional[image];
        if (!integral(translation))
        {
            return false;
        }
        const ModuleBase::Vector3<double> cell = integer_image(translation);
        const double argument = ModuleBase::TWO_PI * (target_q * cell);
        candidate.density_mode_phase[atom] = std::polar(1.0, argument);
    }
    op = candidate;
    return true;
}

std::vector<QModeOp> build_q_mode_images(
    const std::vector<ModeOpImage> &space_group,
    const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &q_fractional,
    bool include_time_reversal)
{
    std::vector<QModeOp> result;
    const int branches = include_time_reversal ? 2 : 1;
    for (const ModeOpImage &spatial : space_group)
    {
        for (int branch = 0; branch < branches; ++branch)
        {
            const bool conjugate = branch == 1;
            const double sign = conjugate ? -1.0 : 1.0;
            const ModuleBase::Vector3<double> rotated = q_fractional * spatial.kg;
            const ModuleBase::Vector3<double> shift = rotated * sign - q_fractional;
            if (!integral(shift))
            {
                continue;
            }
            QModeOp op;
            const bool valid =
                build_q_mode_image(spatial, positions_fractional, q_fractional, q_fractional, conjugate, op);
            if (!valid)
            {
                return std::vector<QModeOp>();
            }
            result.push_back(op);
        }
    }
    return result;
}

bool build_q_harmonic_maps(
    std::vector<QModeOp> &ops, const ModuleBase::Vector3<double> &q_fractional,
    const std::vector<ModuleBase::Vector3<int>> &millers)
{
    if (ops.empty() || millers.empty())
    {
        return false;
    }
    typedef std::array<int, 3> Key;
    std::map<Key, int> indices;
    const int size = static_cast<int>(millers.size());
    for (int ig = 0; ig < size; ++ig)
    {
        const Key key = {{millers[ig].x, millers[ig].y, millers[ig].z}};
        if (!indices.insert(std::make_pair(key, ig)).second)
        {
            return false;
        }
    }
    bool complete = true;
    for (QModeOp &op : ops)
    {
        op.harmonic_image.assign(size, -1);
        op.harmonic_phase.assign(size, std::complex<double>());
        std::vector<bool> seen(size, false);
        for (int ig = 0; ig < size; ++ig)
        {
            const ModuleBase::Vector3<double> source(millers[ig].x, millers[ig].y, millers[ig].z);
            const double sign = op.conjugate ? -1.0 : 1.0;
            const ModuleBase::Vector3<double> rotated = source * op.spatial.kg;
            const ModuleBase::Vector3<double> image = rotated * sign + op.q_shift;
            if (!integral(image))
            {
                complete = false;
                continue;
            }
            const Key key = {{static_cast<int>(std::lround(image.x)), static_cast<int>(std::lround(image.y)),
                static_cast<int>(std::lround(image.z))}};
            const std::map<Key, int>::const_iterator found = indices.find(key);
            if (found == indices.end() || seen[found->second])
            {
                complete = false;
                continue;
            }
            seen[found->second] = true;
            op.harmonic_image[ig] = found->second;
            const ModuleBase::Vector3<double> wave = image + q_fractional;
            const double argument = -ModuleBase::TWO_PI * (wave * op.spatial.gtrans_frac);
            op.harmonic_phase[ig] = std::polar(1.0, argument);
        }
    }
    return complete;
}

void project_q_drho_modes(
    const std::vector<std::vector<std::complex<double>>> &input, const std::vector<QModeOp> &ops,
    std::vector<std::vector<std::complex<double>>> &output)
{
    if (ops.empty() || input.empty())
    {
        ModuleBase::WARNING_QUIT("project_q_drho_modes", "missing finite-q mode-action table or response");
    }
    const int nat = static_cast<int>(ops[0].spatial.image_atom.size());
    const int size = static_cast<int>(input[0].size());
    if (static_cast<int>(input.size()) != 3 * nat)
    {
        ModuleBase::WARNING_QUIT("project_q_drho_modes", "response does not contain all Cartesian modes");
    }
    for (const std::vector<std::complex<double>> &mode : input)
    {
        if (static_cast<int>(mode.size()) != size)
        {
            ModuleBase::WARNING_QUIT("project_q_drho_modes", "inconsistent response harmonic dimensions");
        }
    }
    const std::vector<std::complex<double>> zero(size);
    output.assign(3 * nat, zero);
    const double weight = 1.0 / ops.size();
    for (const QModeOp &op : ops)
    {
        const double rotation[3][3] = {{op.spatial.rot_cart.e11, op.spatial.rot_cart.e12, op.spatial.rot_cart.e13},
            {op.spatial.rot_cart.e21, op.spatial.rot_cart.e22, op.spatial.rot_cart.e23},
            {op.spatial.rot_cart.e31, op.spatial.rot_cart.e32, op.spatial.rot_cart.e33}};
        if (static_cast<int>(op.harmonic_image.size()) != size || static_cast<int>(op.harmonic_phase.size()) != size)
        {
            ModuleBase::WARNING_QUIT("project_q_drho_modes", "harmonic map has not been prepared");
        }
        for (int ig = 0; ig < size; ++ig)
        {
            const int image = op.harmonic_image[ig];
            if (image < 0 || image >= size)
            {
                ModuleBase::WARNING_QUIT("project_q_drho_modes", "finite-q harmonic support is not closed");
            }
            for (int atom = 0; atom < nat; ++atom)
            {
                const int target_atom = op.spatial.image_atom[atom];
                const std::complex<double> phase = weight * op.harmonic_phase[ig] * op.density_mode_phase[atom];
                for (int direction = 0; direction < 3; ++direction)
                {
                    for (int source_direction = 0; source_direction < 3; ++source_direction)
                    {
                        const std::complex<double> source = input[3 * atom + source_direction][ig];
                        const std::complex<double> value = op.conjugate ? std::conj(source) : source;
                        output[3 * target_atom + direction][image] +=
                            rotation[direction][source_direction] * phase * value;
                    }
                }
            }
        }
    }
}

void reconstruct_q_matrix(const std::vector<QModeOp> &ops, ModuleBase::ComplexMatrix &matrix)
{
    if (ops.empty())
    {
        ModuleBase::WARNING_QUIT("reconstruct_q_matrix", "missing finite-q mode-action table");
    }
    const int nat = static_cast<int>(ops[0].spatial.image_atom.size());
    const int size = 3 * nat;
    if (matrix.nr != size || matrix.nc != size)
    {
        ModuleBase::WARNING_QUIT("reconstruct_q_matrix", "matrix does not contain all Cartesian modes");
    }
    const ModuleBase::ComplexMatrix original = matrix;
    matrix.zero_out();
    const double weight = 1.0 / ops.size();
    for (const QModeOp &op : ops)
    {
        const double rotation[3][3] = {{op.spatial.rot_cart.e11, op.spatial.rot_cart.e12, op.spatial.rot_cart.e13},
            {op.spatial.rot_cart.e21, op.spatial.rot_cart.e22, op.spatial.rot_cart.e23},
            {op.spatial.rot_cart.e31, op.spatial.rot_cart.e32, op.spatial.rot_cart.e33}};
        for (int row = 0; row < size; ++row)
        {
            const int target_row_atom = op.spatial.image_atom[row / 3];
            for (int column = 0; column < size; ++column)
            {
                const int target_column_atom = op.spatial.image_atom[column / 3];
                const std::complex<double> phase =
                    std::conj(op.density_mode_phase[row / 3]) * op.density_mode_phase[column / 3];
                const std::complex<double> source = original(row, column);
                const std::complex<double> value = op.conjugate ? std::conj(source) : source;
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = 0; j < 3; ++j)
                    {
                        matrix(3 * target_row_atom + i, 3 * target_column_atom + j) +=
                            weight * phase * rotation[i][row % 3] * rotation[j][column % 3] * value;
                    }
                }
            }
        }
    }
}
} // namespace ModuleDFPT
