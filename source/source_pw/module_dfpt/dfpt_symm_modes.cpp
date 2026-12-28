#include "dfpt_symm.h"

#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <complex>
#include <vector>

namespace ModuleDFPT
{

std::vector<ModeOpImage> build_mode_images(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    const ModuleBase::Vector3<double> *gtrans,
    const std::vector<std::vector<int>> &atom_images,
    int nops,
    int nat)
{
    ModuleBase::TITLE("DFPT_Symm", "build_mode_images");
    ModuleBase::timer::start("DFPT_Symm", "build_mode_images");
    std::vector<ModeOpImage> table;
    if (gmatrix == nullptr || gtrans == nullptr || nops <= 0 || nat <= 0)
    {
        ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
        return table;
    }
    if (static_cast<int>(atom_images.size()) < nops)
    {
        ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
        return table;
    }
    const ModuleBase::Matrix3 inv_lat = latvec.Inverse();
    for (int iop = 0; iop < nops; ++iop)
    {
        ModeOpImage image;
        if (static_cast<int>(atom_images[iop].size()) != nat)
        {
            ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
            return std::vector<ModeOpImage>();
        }
        // Positions are row vectors: x' = x*S+t. Cartesian column
        // displacements therefore transform with (A^-1 S A)^T, whereas
        // Fourier Miller ROWS transform with S^-T. These representations
        // coincide only on an orthogonal unit lattice.
        image.rot_cart = (inv_lat * gmatrix[iop] * latvec).Transpose();
        image.kg = gmatrix[iop].Inverse().Transpose();
        image.gtrans_frac = gtrans[iop];
        image.image_atom.assign(nat, -1);
        std::vector<bool> seen(nat, false);
        for (int iat = 0; iat < nat; ++iat)
        {
            const int iat_img = atom_images[iop][iat];
            if (iat_img < 0 || iat_img >= nat)
            {
                ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
                return std::vector<ModeOpImage>();
            }
            if (seen[iat_img])
            {
                ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
                return std::vector<ModeOpImage>();
            }
            seen[iat_img] = true;
            image.image_atom[iat] = iat_img;
        }
        table.push_back(image);
    }
    ModuleBase::timer::end("DFPT_Symm", "build_mode_images");
    return table;
}

void reconstruct_gamma_matrix(const std::vector<ModeOpImage> &ops, ModuleBase::ComplexMatrix &matrix)
{
    ModuleBase::TITLE("DFPT_Symm", "reconstruct_gamma_matrix");
    ModuleBase::timer::start("DFPT_Symm", "reconstruct_gamma_matrix");
    if (ops.empty())
    {
        ModuleBase::timer::end("DFPT_Symm", "reconstruct_gamma_matrix");
        return;
    }
    const int nmodes = matrix.nr;
    const int nat = nmodes / 3;
    if (matrix.nc != nmodes || nmodes != 3 * nat)
    {
        ModuleBase::WARNING_QUIT("DFPT_Symm::reconstruct_gamma_matrix", "expected a square 3N response matrix");
    }
    ModuleBase::ComplexMatrix result(nmodes, nmodes, true);
    const double weight = 1.0 / static_cast<double>(ops.size());
    for (const ModeOpImage &op : ops)
    {
        if (static_cast<int>(op.image_atom.size()) != nat)
        {
            ModuleBase::WARNING_QUIT("DFPT_Symm::reconstruct_gamma_matrix", "atom-map size mismatch");
        }
        std::vector<bool> seen(nat, false);
        for (int atom = 0; atom < nat; ++atom)
        {
            const int image = op.image_atom[atom];
            if (image < 0 || image >= nat)
            {
                ModuleBase::WARNING_QUIT("DFPT_Symm::reconstruct_gamma_matrix", "atom image is out of range");
            }
            if (seen[image])
            {
                ModuleBase::WARNING_QUIT("DFPT_Symm::reconstruct_gamma_matrix", "atom map is not a permutation");
            }
            seen[image] = true;
        }
        const double rotation[3][3] = {{op.rot_cart.e11, op.rot_cart.e12, op.rot_cart.e13},
            {op.rot_cart.e21, op.rot_cart.e22, op.rot_cart.e23}, {op.rot_cart.e31, op.rot_cart.e32, op.rot_cart.e33}};
        for (int a = 0; a < nmodes; ++a)
        {
            for (int b = 0; b < nmodes; ++b)
            {
                for (int i = 0; i < 3; ++i)
                {
                    const int row = 3 * op.image_atom[a / 3] + i;
                    for (int j = 0; j < 3; ++j)
                    {
                        const int col = 3 * op.image_atom[b / 3] + j;
                        result(row, col) += weight * rotation[i][a % 3] * rotation[j][b % 3] * matrix(a, b);
                    }
                }
            }
        }
    }
    // Gamma and nonmagnetic response: the -k partner is the conjugate
    // contribution. This also covers noncentrosymmetric groups whose
    // spatial operations alone do not generate every TR star member.
    for (int i = 0; i < nmodes; ++i)
    {
        for (int j = 0; j < nmodes; ++j)
        {
            matrix(i, j) = result(i, j).real();
        }
    }
    ModuleBase::timer::end("DFPT_Symm", "reconstruct_gamma_matrix");
}

} // namespace ModuleDFPT
