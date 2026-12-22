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

std::vector<QModeOp> build_q_mode_images(
    const std::vector<ModeOpImage> &space_group, const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &q_fractional)
{
    std::vector<QModeOp> result;
    const int nat = static_cast<int>(positions_fractional.size());
    if (nat == 0)
    {
        return result;
    }
    for (const ModeOpImage &spatial : space_group)
    {
        const ModuleBase::Vector3<double> shift = q_fractional * spatial.kg - q_fractional;
        if (!integral(shift))
        {
            continue;
        }
        if (static_cast<int>(spatial.image_atom.size()) != nat)
        {
            return std::vector<QModeOp>();
        }
        QModeOp op;
        op.spatial = spatial;
        op.q_shift = integer_image(shift);
        op.density_mode_phase.resize(nat);
        const ModuleBase::Matrix3 direct = spatial.kg.Inverse().Transpose();
        std::vector<bool> seen(nat, false);
        for (int atom = 0; atom < nat; ++atom)
        {
            const int image = spatial.image_atom[atom];
            if (image < 0 || image >= nat || seen[image])
            {
                return std::vector<QModeOp>();
            }
            seen[image] = true;
            const ModuleBase::Vector3<double> translation =
                positions_fractional[atom] * direct + spatial.gtrans_frac - positions_fractional[image];
            if (!integral(translation))
            {
                return std::vector<QModeOp>();
            }
            const ModuleBase::Vector3<double> cell = integer_image(translation);
            const double argument = ModuleBase::TWO_PI * (q_fractional * cell);
            op.density_mode_phase[atom] = std::polar(1.0, argument);
        }
        result.push_back(op);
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
    typedef std::array<int, 3> MillerIndex;
    std::map<MillerIndex, int> g_indices;
    const int size = static_cast<int>(millers.size());
    for (int ig = 0; ig < size; ++ig)
    {
        const MillerIndex g_hkl = {{millers[ig].x, millers[ig].y, millers[ig].z}};
        const bool new_g = g_indices.emplace(g_hkl, ig).second;
        if (!new_g)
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
            const ModuleBase::Vector3<double> image = source * op.spatial.kg + op.q_shift;
            if (!integral(image))
            {
                complete = false;
                continue;
            }
            const MillerIndex image_hkl = {{static_cast<int>(std::lround(image.x)),
                static_cast<int>(std::lround(image.y)), static_cast<int>(std::lround(image.z))}};
            const std::map<MillerIndex, int>::const_iterator found = g_indices.find(image_hkl);
            const bool valid_image = found != g_indices.end() && !seen[found->second];
            if (!valid_image)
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
    const std::vector<std::vector<std::complex<double>>> &drho_g, const std::vector<QModeOp> &ops,
    std::vector<std::vector<std::complex<double>>> &sym_drho_g)
{
    const bool missing_drho = ops.empty() || drho_g.empty();
    if (missing_drho)
    {
        ModuleBase::WARNING_QUIT("project_q_drho_modes", "missing finite-q mode-action table or response");
    }
    const int nat = static_cast<int>(ops[0].spatial.image_atom.size());
    const int size = static_cast<int>(drho_g[0].size());
    const int nmodes = 3 * nat;
    if (static_cast<int>(drho_g.size()) != nmodes)
    {
        ModuleBase::WARNING_QUIT("project_q_drho_modes", "response does not contain all Cartesian modes");
    }
    for (const std::vector<std::complex<double>> &mode_drho : drho_g)
    {
        if (static_cast<int>(mode_drho.size()) != size)
        {
            ModuleBase::WARNING_QUIT("project_q_drho_modes", "inconsistent response harmonic dimensions");
        }
    }
    const std::vector<std::complex<double>> zero(size);
    sym_drho_g.assign(nmodes, zero);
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
                        const int dest_mode = 3 * target_atom + direction;
                        const int src_mode = 3 * atom + source_direction;
                        sym_drho_g[dest_mode][image] +=
                            rotation[direction][source_direction] * phase * drho_g[src_mode][ig];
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
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = 0; j < 3; ++j)
                    {
                        matrix(3 * target_row_atom + i, 3 * target_column_atom + j) +=
                            weight * phase * rotation[i][row % 3] * rotation[j][column % 3] * original(row, column);
                    }
                }
            }
        }
    }
}
} // namespace ModuleDFPT
