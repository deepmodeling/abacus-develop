#include "dfpt_symm.h"

#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_cell/module_symmetry/symmetry.h"

#include <cmath>
#include <vector>

namespace ModuleDFPT
{

bool has_gamma_tr_reduction(
    int symmetry_mode,
    int spatial_operation_count,
    int full_mesh_count,
    int representative_count,
    const std::vector<std::map<int, ModuleBase::Vector3<double>>> &k_stars)
{
    if (symmetry_mode == 0)
    {
        return representative_count > 0 && full_mesh_count > representative_count;
    }
    if (symmetry_mode != 1 || spatial_operation_count <= 0)
    {
        return false;
    }
    typedef std::map<int, ModuleBase::Vector3<double>> KStar;
    for (const KStar &star : k_stars)
    {
        for (const KStar::value_type &member : star)
        {
            if (member.first >= spatial_operation_count)
            {
                return true;
            }
        }
    }
    return false;
}

std::vector<int> little_group_of_q(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    int nops,
    const ModuleBase::Vector3<double> &q_cart)
{
    ModuleBase::TITLE("DFPT_Symm", "little_group_of_q");
    ModuleBase::timer::start("DFPT_Symm", "little_group_of_q");
    std::vector<int> group;
    if (gmatrix == nullptr || nops <= 0)
    {
        ModuleBase::timer::end("DFPT_Symm", "little_group_of_q");
        return group;
    }
    // cartesian rotation images of the fractional operations, following
    // the symmetrize_mat3 construction (R = latvec^-1 G latvec)
    const ModuleBase::Matrix3 inv_lat = latvec.Inverse();
    // direct primitive vectors (rows of latvec) for the reciprocal test
    const ModuleBase::Vector3<double> a1(latvec.e11, latvec.e12, latvec.e13);
    const ModuleBase::Vector3<double> a2(latvec.e21, latvec.e22, latvec.e23);
    const ModuleBase::Vector3<double> a3(latvec.e31, latvec.e32, latvec.e33);
    const double tol = 1.0e-6; ///< empirical parameter: integrality roundoff of the double dot products
    for (int iop = 0; iop < nops; ++iop)
    {
        const ModuleBase::Matrix3 rot = inv_lat * gmatrix[iop] * latvec;
        const ModuleBase::Vector3<double> rq = rot * q_cart;
        for (int s = 1; s >= -1; s -= 2)
        {
            const ModuleBase::Vector3<double> diff = (s == 1) ? (rq - q_cart) : (rq + q_cart);
            const double d1 = diff * a1 / ModuleBase::TWO_PI;
            const double d2 = diff * a2 / ModuleBase::TWO_PI;
            const double d3 = diff * a3 / ModuleBase::TWO_PI;
            const bool recip = std::abs(d1 - std::round(d1)) < tol && std::abs(d2 - std::round(d2)) < tol &&
                               std::abs(d3 - std::round(d3)) < tol;
            if (recip)
            {
                group.push_back(iop);
                break; // either branch suffices; keep each operation once
            }
        }
    }
    ModuleBase::timer::end("DFPT_Symm", "little_group_of_q");
    return group;
}

namespace
{

/// wrap a fractional coordinate component to [0, 1) with an exact-1 snap
ModuleBase::Vector3<double> wrap01(const ModuleBase::Vector3<double> &v)
{
    const double c[3] = {v.x, v.y, v.z};
    double r[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
    {
        r[i] = c[i] - std::floor(c[i] + 1.0e-9);
        if (std::abs(r[i] - 1.0) < 1.0e-9)
        {
            r[i] = 0.0;
        }
    }
    return ModuleBase::Vector3<double>(r[0], r[1], r[2]);
}

/// lexicographic (x, y, z) ordering for representative selection
bool k_less(const ModuleBase::Vector3<double> &a, const ModuleBase::Vector3<double> &b)
{
    if (a.x != b.x)
    {
        return a.x < b.x;
    }
    if (a.y != b.y)
    {
        return a.y < b.y;
    }
    return a.z < b.z;
}

} // namespace

std::vector<KQPair> kq_pair_reps(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    int nops,
    const ModuleBase::Vector3<double> &q_frac,
    const std::vector<ModuleBase::Vector3<double>> &mesh_frac)
{
    ModuleBase::TITLE("DFPT_Symm", "kq_pair_reps");
    ModuleBase::timer::start("DFPT_Symm", "kq_pair_reps");
    std::vector<KQPair> pairs;
    const int nmesh = static_cast<int>(mesh_frac.size());
    if (gmatrix == nullptr || nops <= 0 || nmesh == 0)
    {
        ModuleBase::timer::end("DFPT_Symm", "kq_pair_reps");
        return pairs;
    }
    // reciprocal map k_cart = 2pi latvec^-1 k_frac (the columns of
    // 2pi latvec^-1 are the reciprocal primitive vectors b_i, satisfying
    // b_i . a_j = 2pi delta_ij with a_j the latvec rows); the transposed
    // variant 2pi (latvec^-1)^T differs for non-symmetric basis matrices
    // and was only accidentally right for the fcc tests
    const ModuleBase::Matrix3 inv_lat = latvec.Inverse();
    const ModuleBase::Matrix3 b_mat = inv_lat * ModuleBase::TWO_PI;
    const ModuleBase::Matrix3 lat = latvec;
    const ModuleBase::Vector3<double> q_cart = b_mat * q_frac;
    const ModuleBase::Vector3<double> a1(lat.e11, lat.e12, lat.e13);
    const ModuleBase::Vector3<double> a2(lat.e21, lat.e22, lat.e23);
    const ModuleBase::Vector3<double> a3(lat.e31, lat.e32, lat.e33);
    // unitary little co-group (s = +1 branch): R q = q + G
    std::vector<ModuleBase::Matrix3> unitary;
    const double tol = 1.0e-6;
    for (int iop = 0; iop < nops; ++iop)
    {
        const ModuleBase::Matrix3 rot = inv_lat * gmatrix[iop] * lat;
        const ModuleBase::Vector3<double> rq = rot * q_cart;
        const ModuleBase::Vector3<double> diff = rq - q_cart;
        const double d1 = diff * a1 / ModuleBase::TWO_PI;
        const double d2 = diff * a2 / ModuleBase::TWO_PI;
        const double d3 = diff * a3 / ModuleBase::TWO_PI;
        const bool recip = std::abs(d1 - std::round(d1)) < tol && std::abs(d2 - std::round(d2)) < tol &&
                           std::abs(d3 - std::round(d3)) < tol;
        if (recip)
        {
            unitary.push_back(rot);
        }
    }
    // cartesian images of the mesh for the orbit partition; membership is
    // compared as wrapped FRACTIONAL coordinates because a rotation image
    // may differ from a mesh point by a reciprocal-lattice vector (the
    // wrapping orbits): a raw cartesian comparison silently splits those
    // orbits, which the fcc 2x2x2 tests missed only because their star
    // images land exactly on mesh points
    std::vector<ModuleBase::Vector3<double>> mesh_cart(nmesh);
    std::vector<ModuleBase::Vector3<double>> mesh_wrap(nmesh);
    for (int ik = 0; ik < nmesh; ++ik)
    {
        mesh_cart[ik] = b_mat * mesh_frac[ik];
        mesh_wrap[ik] = wrap01(mesh_frac[ik]);
    }
    const ModuleBase::Matrix3 inv_b = b_mat.Inverse();
    std::vector<bool> seen(nmesh, false);
    const double match_tol = 1.0e-6;
    for (int ik = 0; ik < nmesh; ++ik)
    {
        if (seen[ik])
        {
            continue;
        }
        // orbit of ik; membership against the mesh modulo the reciprocal
        // lattice through the wrapped fractional images
        std::vector<int> members;
        for (int idx = 0; idx < nmesh; ++idx)
        {
            if (seen[idx] && idx != ik)
            {
                continue;
            }
            for (const ModuleBase::Matrix3 &rot : unitary)
            {
                const ModuleBase::Vector3<double> image = inv_b * (rot * mesh_cart[idx]);
                const ModuleBase::Vector3<double> image_wrap = wrap01(image);
                if (std::abs(image_wrap.x - mesh_wrap[ik].x) < match_tol &&
                    std::abs(image_wrap.y - mesh_wrap[ik].y) < match_tol &&
                    std::abs(image_wrap.z - mesh_wrap[ik].z) < match_tol)
                {
                    members.push_back(idx);
                    break;
                }
            }
        }
        // canonical representative: lexicographically smallest k_frac
        int rep = members.front();
        for (const int idx : members)
        {
            if (k_less(mesh_frac[idx], mesh_frac[rep]))
            {
                rep = idx;
            }
        }
        for (const int idx : members)
        {
            seen[idx] = true;
        }
        KQPair pair;
        pair.k_frac = wrap01(mesh_frac[rep]);
        pair.kq_frac = wrap01(mesh_frac[rep] + q_frac);
        pair.orbit_size = static_cast<int>(members.size());
        pairs.push_back(pair);
    }
    ModuleBase::timer::end("DFPT_Symm", "kq_pair_reps");
    return pairs;
}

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
