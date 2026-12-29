#include "dfpt_q0.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace ModuleDFPT
{

namespace
{

/// element accessor for ModuleBase::Matrix3 (row i, column j); the public
/// interface only exposes the named e11..e33 members
inline double me(const ModuleBase::Matrix3 &m, int i, int j)
{
    switch (3 * i + j)
    {
    case 0:
        return m.e11;
    case 1:
        return m.e12;
    case 2:
        return m.e13;
    case 3:
        return m.e21;
    case 4:
        return m.e22;
    case 5:
        return m.e23;
    case 6:
        return m.e31;
    case 7:
        return m.e32;
    default:
        return m.e33;
    }
}

/// folded fractional equality with the lattice periodicity absorbed
inline bool folded_equal(double a, double b, double tol)
{
    const double d = std::abs(a - b);
    return d < tol || std::abs(d - 1.0) < tol;
}

/// true if kp differs from every already-folded star member
bool is_new_member(const std::vector<ModuleBase::Vector3<double>> &kfolds, const ModuleBase::Vector3<double> &kp)
{
    const double kfold_tol = 1.0e-5; ///< empirical parameter: folded fractional-coordinate match tolerance
    for (size_t im = 0; im < kfolds.size(); ++im)
    {
        if (folded_equal(kp.x, kfolds[im].x, kfold_tol) && folded_equal(kp.y, kfolds[im].y, kfold_tol) &&
            folded_equal(kp.z, kfolds[im].z, kfold_tol))
        {
            return false;
        }
    }
    return true;
}

/// atom image map iat -> image atom of the j-th symmetry operation
/// (direct-space gmatrix/gtrans pair; species map onto themselves).
/// Returns false when some atom has no same-species image, i.e. the
/// operation set is inconsistent with the structure.
bool make_atom_map(
    const UnitCell &ucell,
    const ModuleSymmetry::Symmetry &symm,
    int j,
    std::vector<int> &atom_map)
{
    const int nat = ucell.nat;
    const double tau_match_tol = 1.0e-4; ///< empirical parameter: direct-space atom-image match tolerance
    atom_map.assign(nat, -1);
    for (int iat = 0; iat < nat; ++iat)
    {
        const int it = ucell.iat2it[iat];
        const int ia = ucell.iat2ia[iat];
        ModuleBase::Vector3<double> tp = ucell.atoms[it].taud[ia] * symm.gmatrix[j] + symm.gtrans[j];
        tp.x -= std::floor(tp.x);
        tp.y -= std::floor(tp.y);
        tp.z -= std::floor(tp.z);
        for (int jat = 0; jat < nat; ++jat)
        {
            if (ucell.iat2it[jat] != it)
            {
                continue; // a species maps onto itself
            }
            const int ja = ucell.iat2ia[jat];
            const ModuleBase::Vector3<double> &tq = ucell.atoms[it].taud[ja];
            if (folded_equal(tp.x, tq.x, tau_match_tol) && folded_equal(tp.y, tq.y, tau_match_tol) &&
                folded_equal(tp.z, tq.z, tau_match_tol))
            {
                atom_map[iat] = jat;
                break;
            }
        }
        if (atom_map[iat] < 0)
        {
            return false;
        }
    }
    return true;
}

/// [ik][v][ig] wave-function / response coefficients over the k mesh
typedef std::vector<std::vector<std::vector<std::complex<double>>>> KMeshCoeffs;

bool has_band_shape(const KMeshCoeffs &leg, const ModuleBase::matrix &wg)
{
    const bool mesh_ok = leg.size() == static_cast<size_t>(wg.nr);
    const size_t nbands = static_cast<size_t>(wg.nc);
    return mesh_ok && std::all_of(
                          leg.begin(), leg.end(),
                          [nbands](const KMeshCoeffs::value_type &bands) { return bands.size() == nbands; });
}

bool valid_position(const ModulePW::PW_Basis_K &wfc, const ModuleBase::matrix &wg, const std::vector<KMeshCoeffs> &pos)
{
    if (pos.size() != 3)
    {
        return false;
    }
    for (const KMeshCoeffs &axis : pos)
    {
        if (!has_band_shape(axis, wg))
        {
            return false;
        }
    }
    for (int ik = 0; ik < wg.nr; ++ik)
    {
        for (int ib = 0; ib < wg.nc; ++ib)
        {
            // A nonfinite weight can otherwise look like an empty band.
            const double weight = wg(ik, ib);
            if (!std::isfinite(weight))
            {
                return false;
            }
            if (!dfpt_band_occupied(wg, ik, ib))
            {
                continue;
            }
            for (const KMeshCoeffs &axis : pos)
            {
                if (axis[ik][ib].size() != static_cast<size_t>(wfc.npwk[ik]))
                {
                    return false;
                }
            }
        }
    }
    return true;
}

/// Accumulate one local column of chi_k for an electric field or an atomic displacement.
bool add_chi_column(
    const ModulePW::PW_Basis_K &wfc,
    const ModuleBase::matrix &wg,
    const std::vector<KMeshCoeffs> &pos,
    const KMeshCoeffs &dpsi,
    int idir,
    std::vector<ModuleBase::matrix> &chi_k)
{
    if (!has_band_shape(dpsi, wg))
    {
        return false;
    }
    for (int ik = 0; ik < wg.nr; ++ik)
    {
        const int npw_k = wfc.npwk[ik];
        for (int ib = 0; ib < wg.nc; ++ib)
        {
            if (!dfpt_band_occupied(wg, ik, ib))
            {
                continue;
            }
            const std::vector<std::complex<double>> &dpsi_g = dpsi[ik][ib];
            if (dpsi_g.size() != static_cast<size_t>(npw_k))
            {
                return false;
            }
            for (int a = 0; a < 3; ++a)
            {
                const std::vector<std::complex<double>> &pos_g = pos[a][ik][ib];
                // Re(conj(Y) * dpsi) = Re(Y) Re(dpsi) + Im(Y) Im(dpsi) for either order of the two responses.
                double overlap = 0.0;
                for (int ig = 0; ig < npw_k; ++ig)
                {
                    overlap += pos_g[ig].real() * dpsi_g[ig].real() + pos_g[ig].imag() * dpsi_g[ig].imag();
                }
                chi_k[ik](a, idir) += wg(ik, ib) * overlap;
            }
        }
    }
    return true;
}

/// star average of the partial tensors: eps += (1/n_star) R chi(k) R^T
void star_average_eps(
    const std::vector<std::vector<DFPT_Q0::StarMember>> &stars, const std::vector<ModuleBase::matrix> &chi_k,
    ModuleBase::matrix &eps)
{
    const int nk = static_cast<int>(stars.size());
    for (int ik = 0; ik < nk; ++ik)
    {
        const double inv_nstar = 1.0 / static_cast<double>(stars[ik].size());
        for (size_t im = 0; im < stars[ik].size(); ++im)
        {
            double rot[9];
            DFPT_Q0::rotate_tensor(stars[ik][im].cart, chi_k[ik], rot);
            for (int a = 0; a < 3; ++a)
            {
                for (int b = 0; b < 3; ++b)
                {
                    eps(a, b) += inv_nstar * rot[3 * a + b];
                }
            }
        }
    }
}

/// star-credit the atom-resolved partials: the partial at member Rk is
/// R chi(k) R^T and is credited to the image atom R(iat)
void credit_star_born(
    const std::vector<std::vector<DFPT_Q0::StarMember>> &stars,
    const std::vector<ModuleBase::matrix> &chi_k,
    int iat,
    std::vector<ModuleBase::matrix> &zacc)
{
    const int nk = static_cast<int>(stars.size());
    for (int ik = 0; ik < nk; ++ik)
    {
        const double inv_nstar = 1.0 / static_cast<double>(stars[ik].size());
        for (size_t im = 0; im < stars[ik].size(); ++im)
        {
            const DFPT_Q0::StarMember &mem = stars[ik][im];
            const int jat = (mem.atom_map.empty()) ? iat : mem.atom_map[iat];
            double rot[9];
            DFPT_Q0::rotate_tensor(mem.cart, chi_k[ik], rot);
            for (int a = 0; a < 3; ++a)
            {
                for (int d = 0; d < 3; ++d)
                {
                    zacc[jat](a, d) += inv_nstar * rot[3 * a + d];
                }
            }
        }
    }
}

/// Finish all tensors before publishing any atom, including the ionic diagonal.
bool store_born(const UnitCell &ucell, std::vector<ModuleBase::matrix> &zstar, DFPT_PW_Data &response)
{
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const int it = ucell.iat2it[iat];
        const double zion = ucell.atoms[it].ncpp.zv;
        for (int a = 0; a < 3; ++a)
        {
            for (int d = 0; d < 3; ++d)
            {
                double &charge = zstar[iat](a, d);
                charge = -2.0 * charge + (a == d ? zion : 0.0);
                if (!std::isfinite(charge))
                {
                    return false;
                }
            }
        }
    }
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        response.set_born(iat, zstar[iat]);
    }
    return true;
}

} // namespace

void DFPT_Q0::init(
    UnitCell &ucell,
    ModulePW::PW_Basis *pw_rho,
    ModulePW::PW_Basis_K *pw_wfc,
    DFPT_Pert *pert)
{
    ModuleBase::TITLE("DFPT_Q0", "init");
    ModuleBase::timer::start("DFPT_Q0", "init");
    ucell_ = &ucell;
    pw_rho_ = pw_rho;
    pw_wfc_ = pw_wfc;
    pert_ = pert;
    stars_.clear();
    ModuleBase::timer::end("DFPT_Q0", "init");
}

void DFPT_Q0::build_stars(int nk)
{
    ModuleBase::TITLE("DFPT_Q0", "build_stars");
    ModuleBase::timer::start("DFPT_Q0", "build_stars");
    // every k starts with the identity member (also the permanent fallback)
    stars_.assign(nk, std::vector<StarMember>(1, StarMember()));
    if (ucell_ == nullptr || pw_wfc_ == nullptr || pw_wfc_->kvec_d == nullptr)
    {
        ModuleBase::timer::end("DFPT_Q0", "build_stars");
        return;
    }
    const ModuleSymmetry::Symmetry &symm = ucell_->symm;
    if (symm.nrotk <= 0)
    {
        // no point-group analysis (symmetry off / unreduced mesh): the
        // stored list is already the full mesh, identity members only
        ModuleBase::timer::end("DFPT_Q0", "build_stars");
        return;
    }
    const int nat = ucell_->nat;
    std::vector<ModuleBase::Vector3<double>> kfolds;
    for (int ik = 0; ik < nk; ++ik)
    {
        kfolds.clear();
        // the pre-filled identity member owns the folded k itself
        ModuleBase::Vector3<double> k0 = pw_wfc_->kvec_d[ik];
        k0.x -= std::round(k0.x);
        k0.y -= std::round(k0.y);
        k0.z -= std::round(k0.z);
        kfolds.push_back(k0);
        for (int j = 0; j < symm.nrotk; ++j)
        {
            ModuleBase::Vector3<double> kp = pw_wfc_->kvec_d[ik] * symm.kgmatrix[j];
            // fold to [-0.5, 0.5): star members are grid points, the
            // folded coordinates identify the distinct mesh points
            kp.x -= std::round(kp.x);
            kp.y -= std::round(kp.y);
            kp.z -= std::round(kp.z);
            if (!is_new_member(kfolds, kp))
            {
                continue;
            }
            kfolds.push_back(kp);
            StarMember mem;
            // cartesian form of the same operation: k_frac' = k_frac * K,
            // k_cart = k_frac * G, hence k_cart' = k_cart * (G^-1 K G). That
            // product is the row-convention operator; rotate_tensor applies
            // the column form chi' = R chi R^T, so store the transpose
            const ModuleBase::Matrix3 krow = ucell_->G.Inverse() * symm.kgmatrix[j] * ucell_->G;
            mem.cart = ModuleBase::Matrix3(
                krow.e11, krow.e21, krow.e31, krow.e12, krow.e22, krow.e32, krow.e13, krow.e23, krow.e33);
            if (!make_atom_map(*ucell_, symm, j, mem.atom_map))
            {
                // inconsistent operation set: fall back to identity-only
                // stars for every k (the unreduced-sum behavior)
                stars_.assign(nk, std::vector<StarMember>(1, StarMember()));
                ModuleBase::timer::end("DFPT_Q0", "build_stars");
                return;
            }
            stars_[ik].push_back(mem);
        }
    }
    ModuleBase::timer::end("DFPT_Q0", "build_stars");
}

void DFPT_Q0::rotate_tensor(const ModuleBase::Matrix3 &r, const ModuleBase::matrix &chi, double (&chi_rot)[9])
{
    ModuleBase::TITLE("DFPT_Q0", "rotate_tensor");
    ModuleBase::timer::start("DFPT_Q0", "rotate_tensor");
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            double s = 0.0;
            for (int ap = 0; ap < 3; ++ap)
            {
                for (int bp = 0; bp < 3; ++bp)
                {
                    s += me(r, a, ap) * me(r, b, bp) * chi(ap, bp);
                }
            }
            chi_rot[3 * a + b] = s;
        }
    }
    ModuleBase::timer::end("DFPT_Q0", "rotate_tensor");
}

bool DFPT_Q0::valid_basis(const ModuleBase::matrix &wg, const psi::Psi<std::complex<double>> *states) const
{
    const bool has_weights = wg.c != nullptr && wg.nr > 0 && wg.nc > 0;
    if (!has_weights || !ucell_ || !pw_wfc_ || !pw_wfc_->npwk || pw_wfc_->nks != wg.nr)
    {
        return false;
    }
    for (int ik = 0; ik < wg.nr; ++ik)
    {
        if (pw_wfc_->npwk[ik] <= 0 || pw_wfc_->npwk[ik] > pw_wfc_->npwk_max)
        {
            return false;
        }
    }
    return !states ||
           (states->get_nk() == wg.nr && states->get_nbands() == wg.nc && states->get_nbasis() >= pw_wfc_->npwk_max);
}

bool DFPT_Q0::compute_eps(const ModuleBase::matrix &wg, DFPT_PW_Data &response)
{
    ModuleBase::TITLE("DFPT_Q0", "compute_eps");
    ModuleBase::timer::Scope timer("DFPT_Q0", "compute_eps");
    response.set_dielectric({});
    if (!valid_basis(wg, nullptr))
    {
        return false;
    }
    const int nk = wg.nr;
    const std::vector<KMeshCoeffs> &pos = response.position_legs();
    const std::vector<KMeshCoeffs> &fields = response.field_legs();
    if (fields.size() != 3 || !valid_position(*pw_wfc_, wg, pos))
    {
        return false;
    }
    std::vector<ModuleBase::matrix> chi_k(nk, ModuleBase::matrix(3, 3, true));
    for (int b = 0; b < 3; ++b)
    {
        if (!add_chi_column(*pw_wfc_, wg, pos, fields[b], b, chi_k))
        {
            return false;
        }
    }
    build_stars(nk);
    ModuleBase::matrix eps(3, 3, true);
    // wg carries the full k weight (star size included) times the spin
    // factor 2, so the star-averaged partials sum to the complete
    // Brillouin-zone average: no extra 1/nk normalization
    star_average_eps(stars_, chi_k, eps);
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            // 16 pi / Omega: QE dielec.f90 form eps = 1 - 4*(4pi/Omega)*wk*
            // Re<Y^a|dpsi^E,b> (validated against QE 7.2 Si to 0.06%:
            // 23.6825 here vs 23.6685 QE)
            double &epsilon = eps(a, b);
            epsilon *= -16.0 * ModuleBase::PI / ucell_->omega;
            if (a == b)
            {
                epsilon += 1.0;
            }
            if (!std::isfinite(epsilon))
            {
                return false;
            }
        }
    }
    response.set_dielectric(eps);
    return true;
}

bool DFPT_Q0::compute_born(
    const psi::Psi<std::complex<double>> &psi, const ModuleBase::matrix &wg, DFPT_PW_Data &response)
{
    ModuleBase::TITLE("DFPT_Q0", "compute_born");
    ModuleBase::timer::Scope timer("DFPT_Q0", "compute_born");
    response.clear_born();
    if (!valid_basis(wg, &psi))
    {
        return false;
    }
    const int nk = wg.nr;
    const int nat = ucell_->nat;
    const size_t nmodes = 3 * static_cast<size_t>(nat);
    const std::vector<KMeshCoeffs> &pos = response.position_legs();
    const std::vector<KMeshCoeffs> &disp = response.disp_legs();
    if (nat <= 0 || disp.size() < nmodes || !valid_position(*pw_wfc_, wg, pos))
    {
        return false;
    }
    build_stars(nk);
    std::vector<ModuleBase::matrix> zacc(nat, ModuleBase::matrix(3, 3, true));
    for (int iat = 0; iat < nat; ++iat)
    {
        std::vector<ModuleBase::matrix> chi_k(nk, ModuleBase::matrix(3, 3, true));
        for (int idir = 0; idir < 3; ++idir)
        {
            const size_t mode = 3 * static_cast<size_t>(iat) + idir;
            if (!add_chi_column(*pw_wfc_, wg, pos, disp[mode], idir, chi_k))
            {
                return false;
            }
        }
        credit_star_born(stars_, chi_k, iat, zacc);
    }

    return store_born(*ucell_, zacc, response);
}

} // namespace ModuleDFPT
