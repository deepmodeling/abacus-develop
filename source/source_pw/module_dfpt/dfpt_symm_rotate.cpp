#include "dfpt_symm.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_cell/module_symmetry/symmetry.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace ModuleDFPT
{

void project_drho_modes(
    const std::vector<std::vector<std::complex<double>>> &modes_in,
    const std::vector<ModeOpImage> &ops,
    std::vector<std::vector<std::complex<double>>> &modes_out,
    int *ixyz2ipw,
    int nx,
    int ny,
    int nz,
    int fftnx,
    int fftny,
    int fftnz)
{
    ModuleBase::TITLE("DFPT_Symm", "project_drho_modes");
    ModuleBase::timer::start("DFPT_Symm", "project_drho_modes");
    const int nmodes = static_cast<int>(modes_in.size());
    const int nops = static_cast<int>(ops.size());
    if (nmodes == 0 || nops == 0)
    {
        ModuleBase::timer::end("DFPT_Symm", "project_drho_modes");
        return;
    }
    modes_out.assign(nmodes, std::vector<std::complex<double>>());
    for (int m = 0; m < nmodes; ++m)
    {
        modes_out[m].assign(modes_in[m].size(), std::complex<double>(0.0, 0.0));
    }
    // accumulate the rotated images with the FULL direction-mixing
    // matrices: source atom iat contributes to image_atom[iat], with
    // (R_g)_{i_dir, j_dir} . T_g(A_{iat, j_dir}) summed over the three
    // source directions. Spatial rotation, translation and atom mapping
    // must all describe the SAME forward operation. A
    // dominant-axis truncation (picking one source per destination)
    // would discard off-axis contributions for general rotations.
    const int nat = nmodes / 3;
    std::vector<std::complex<double>> rotated(modes_in[0].size(), std::complex<double>(0.0, 0.0));
    const int npw_rotate = static_cast<int>(rotated.size());
    for (const ModeOpImage &op : ops)
    {
        if (static_cast<int>(op.image_atom.size()) < nat)
        {
            continue;
        }
        for (int iat = 0; iat < nat; ++iat)
        {
            const int iat_img = op.image_atom[iat];
            if (iat_img < 0 || iat_img >= nat)
            {
                continue;
            }
            for (int i_dir = 0; i_dir < 3; ++i_dir)
            {
                const int dest = 3 * iat_img + i_dir;
                for (int j_dir = 0; j_dir < 3; ++j_dir)
                {
                    const double w =
                        (i_dir == 0)
                            ? ((j_dir == 0) ? op.rot_cart.e11 : ((j_dir == 1) ? op.rot_cart.e12 : op.rot_cart.e13))
                            : ((i_dir == 1) ? ((j_dir == 0) ? op.rot_cart.e21
                                                            : ((j_dir == 1) ? op.rot_cart.e22 : op.rot_cart.e23))
                                            : ((j_dir == 0) ? op.rot_cart.e31
                                                            : ((j_dir == 1) ? op.rot_cart.e32 : op.rot_cart.e33)));
                    if (std::abs(w) < 1.0e-12)
                    {
                        continue;
                    }
                    const int src_mode = 3 * iat + j_dir;
                    std::fill(rotated.begin(), rotated.end(), std::complex<double>(0.0, 0.0));
                    ModuleSymmetry::Symmetry::rhog_rotate_one(
                        modes_in[src_mode].data(), rotated.data(), npw_rotate, ixyz2ipw, nx, ny, nz, fftnx, fftny,
                        fftnz, op.kg, op.gtrans_frac);
                    for (size_t ig = 0; ig < modes_out[dest].size(); ++ig)
                    {
                        modes_out[dest][ig] += rotated[ig] * w;
                    }
                }
            }
        }
    }
    const double inv_n = 1.0 / static_cast<double>(nops);
    for (int m = 0; m < nmodes; ++m)
    {
        for (size_t ig = 0; ig < modes_out[m].size(); ++ig)
        {
            modes_out[m][ig] *= inv_n;
        }
    }
    ModuleBase::timer::end("DFPT_Symm", "project_drho_modes");
}

} // namespace ModuleDFPT
