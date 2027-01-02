// Nonlocal displacement derivatives for separable norm-conserving
// projectors. At each band all momentum moments share one PW reduction.

#include "dfpt_overlap.h"
#include "dfpt_pert.h"

#include "source_base/constants.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/tool_quit.h"
#include "source_cell/atom_pseudo.h"

#include <cmath>
#include <complex>
#include <limits>
#include <vector>

#include "source_base/timer.h"
#include "source_base/tool_title.h"

namespace ModuleDFPT
{

namespace
{

/// projector -> (radial beta index, m channel) table matching build_vkb
void nl_projector_table(
    const pseudo &ncpp,
    int nh,
    std::vector<int> &mu_ib,
    std::vector<int> &mu_m)
{
    mu_ib.assign(nh, 0);
    mu_m.assign(nh, 0);
    int mu_idx = 0;
    for (int ib = 0; ib < ncpp.nbeta; ++ib)
    {
        const int l = ncpp.lll[ib];
        for (int m = 0; m < 2 * l + 1; ++m)
        {
            if (mu_idx < nh)
            {
                mu_ib[mu_idx] = ib;
                mu_m[mu_idx] = m;
            }
            ++mu_idx;
        }
    }
}

/// cartesian list of the k (+q) plane waves of one k point (2*pi/lat0 units)
std::vector<ModuleBase::Vector3<double>> nl_gk_list(const ModulePW::PW_Basis_K &pw_wfc, int k_idx, int npwk)
{
    std::vector<ModuleBase::Vector3<double>> gk(npwk);
    for (int ig = 0; ig < npwk; ++ig)
    {
        gk[ig] = pw_wfc.getgpluskcar(k_idx, ig);
    }
    return gk;
}

// Projector moments of <beta|psi> per channel, with K = k + G in inverse bohr.
// First derivative weights are (1, i*K_a).
// Second derivative weights are (1, K_a, K_b, K_a*K_b).
const size_t moment_0 = 0;
const size_t moment_a = 1;
const size_t moment_b = 2;
const size_t moment_ab = 3;
const size_t d1_terms = 2;
const size_t d2_terms = 4;

void check_nl_batch(
    const Parallel::ParaWorld *pw,
    int nh,
    const ModulePW::PW_Basis_K &wfc,
    const psi::Psi<std::complex<double>> &psi,
    int ik)
{
    const int nbands = psi.get_nbands();
    int pool_bands = nbands;
    int pool_nh = nh;
    if (pw != nullptr)
    {
        Parallel::reduce_max(pool_bands, *pw);
        Parallel::reduce_max(pool_nh, *pw);
    }
    const bool same_shape = nbands == pool_bands && nh == pool_nh;
    const size_t max_nh = std::numeric_limits<size_t>::max() / d2_terms;
    const bool nh_ok = nh >= 0 && static_cast<size_t>(nh) <= max_nh;
    const bool counts_ok = same_shape && nh_ok && nbands >= 0;
    const bool has_k = ik >= 0 && ik < wfc.nks && ik < psi.get_nk();
    const int npw = has_k && wfc.npwk ? wfc.npwk[ik] : -1;
    const bool width_ok = npw >= 0 && npw <= wfc.npwk_max && npw <= psi.get_nbasis();
    const bool empty_shard = npw == 0 || nbands == 0;
    const bool has_psi = empty_shard || psi.get_pointer();
    const bool psi_ok = width_ok && has_psi && psi.get_k_first();
    const bool invalid = !counts_ok || !psi_ok;
    if (any_pw_failure(invalid, pw))
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert", "Inconsistent nonlocal projector dimensions within a PW pool.");
    }
}

/// Apply D to each replicated moment with the same magnetic-channel selection.
std::vector<std::complex<double>> nl_d_contract(
    const pseudo &ncpp,
    const std::vector<int> &mu_ib,
    const std::vector<int> &mu_m,
    size_t n_terms,
    const std::vector<std::complex<double>> &becp)
{
    const size_t n_coeffs = becp.size();
    std::vector<std::complex<double>> dbecp(n_coeffs);
    for (int mu = 0; mu < ncpp.nh; ++mu)
    {
        for (int nu = 0; nu < ncpp.nh; ++nu)
        {
            if (mu_m[mu] != mu_m[nu])
            {
                continue;
            }
            const double dij = ncpp.dion(mu_ib[mu], mu_ib[nu]);
            for (size_t iw = 0; iw < n_terms; ++iw)
            {
                dbecp[mu * n_terms + iw] += dij * becp[nu * n_terms + iw];
            }
        }
    }
    return dbecp;
}

} // namespace

void DFPT_Pert::dVnl_dtau(
    int atom_idx,
    int dir,
    const ModuleBase::Vector3<double> &q_cart,
    const psi::Psi<std::complex<double>> &psi,
    int k_idx,
    std::vector<std::vector<std::complex<double>>> &dv_psi)
{
    ModuleBase::TITLE("DFPT_Pert", "dVnl_dtau");
    ModuleBase::timer::start("DFPT_Pert", "dVnl_dtau");
    int it = 0;
    int ia = 0;
    atom_index(atom_idx, it, ia);
    const std::unique_ptr<Parallel::ParaWorld> pw = pw_world(*pw_wfc_);
    const bool missing_atom = ia < 0;
    if (any_pw_failure(missing_atom, pw.get()))
    {
        dv_psi.clear();
        ModuleBase::timer::end("DFPT_Pert", "dVnl_dtau");
        return;
    }
    const pseudo &ncpp = ucell_->atoms[it].ncpp;
    const bool unsupported = ncpp.tvanp || ncpp.has_so;
    if (any_pw_failure(unsupported, pw.get()))
    {
        // the separable NC path documented in C1; ultrasoft and spin-orbit
        // projectors are deferred (their D and augmentation have |k+q| shifts
        // that need the USPP machinery).
        ModuleBase::WARNING_QUIT(
            "DFPT_Pert::dVnl_dtau", "DFPT nonlocal first-order potential is implemented "
                                    "for normal-conserving separable pseudopotentials only.");
    }
    const int nh = ncpp.nh;
    check_nl_batch(pw.get(), nh, *pw_wfc_, psi, k_idx);

    // projector -> (radial beta index, m channel) table, matching build_vkb.
    std::vector<int> mu_ib;
    std::vector<int> mu_m;
    nl_projector_table(ncpp, nh, mu_ib, mu_m);

    // incoming k basis: G = k + G' (pw_wfc k-basis index)
    const int npwk = pw_wfc_->npwk[k_idx];
    const std::vector<ModuleBase::Vector3<double>> gk_in = nl_gk_list(*pw_wfc_, k_idx, npwk);
    std::vector<std::vector<std::complex<double>>> vkb_in;
    build_vkb(it, ia, gk_in, vkb_in);

    // outgoing k+q basis
    DFPT_KQ_Basis kq;
    kq.init(pw_wfc_, pw_rho_, q_cart, k_idx);
    const int npwk_kq = kq.get_npwk();
    std::vector<ModuleBase::Vector3<double>> gk_out(npwk_kq);
    for (int igl = 0; igl < npwk_kq; ++igl)
    {
        gk_out[igl] = kq.get_gpluskq(igl);
    }
    std::vector<std::vector<std::complex<double>>> vkb_out;
    build_vkb(it, ia, gk_out, vkb_out);

    const int nbands = psi.get_nbands();
    dv_psi.assign(nbands, std::vector<std::complex<double>>(npwk_kq, std::complex<double>(0.0, 0.0)));

    const size_t n_coeffs = d1_terms * nh;
    for (int iband = 0; iband < nbands; ++iband)
    {
        const int first_g = 0;
        const std::complex<double> *psi_g = npwk > 0 ? &psi(k_idx, iband, first_g) : nullptr;
        std::vector<std::complex<double>> becp(n_coeffs);
        for (int nu = 0; nu < nh; ++nu)
        {
            const size_t offset = nu * d1_terms;
            for (int ig = 0; ig < npwk; ++ig)
            {
                const std::complex<double> bra_beta = std::conj(vkb_in[nu][ig]);
                const double k_in = ucell_->tpiba * gk_in[ig][dir];
                const std::complex<double> dpsi_g = ModuleBase::IMAG_UNIT * k_in * psi_g[ig];
                becp[offset + moment_0] += bra_beta * psi_g[ig];
                becp[offset + moment_a] += bra_beta * dpsi_g;
            }
        }
        sum_overlaps(becp.data(), becp.size(), pw.get());
        const std::vector<std::complex<double>> dbecp = nl_d_contract(ncpp, mu_ib, mu_m, d1_terms, becp);
        for (int igl = 0; igl < npwk_kq; ++igl)
        {
            // The two projector phases give i (k_in - k_out) in inverse bohr.
            std::complex<double> vnl_psi;
            std::complex<double> vnl_dpsi;
            for (int mu = 0; mu < nh; ++mu)
            {
                const size_t offset = mu * d1_terms;
                vnl_psi += vkb_out[mu][igl] * dbecp[offset + moment_0];
                vnl_dpsi += vkb_out[mu][igl] * dbecp[offset + moment_a];
            }
            const double k_out = ucell_->tpiba * gk_out[igl][dir];
            dv_psi[iband][igl] = vnl_dpsi - ModuleBase::IMAG_UNIT * k_out * vnl_psi;
        }
    }
    ModuleBase::timer::end("DFPT_Pert", "dVnl_dtau");
}

void DFPT_Pert::apply_d2vnl(
    int atom_idx,
    int da,
    int db,
    const ModuleBase::Vector3<double> &q_eff,
    const psi::Psi<std::complex<double>> &psi,
    int k_idx,
    std::vector<std::vector<std::complex<double>>> &d2v_psi) const
{
    ModuleBase::TITLE("DFPT_Pert", "apply_d2vnl");
    ModuleBase::timer::start("DFPT_Pert", "apply_d2vnl");
    int it = 0;
    int ia = 0;
    atom_index(atom_idx, it, ia);
    const std::unique_ptr<Parallel::ParaWorld> pw = pw_world(*pw_wfc_);
    const bool missing_atom = ia < 0;
    if (any_pw_failure(missing_atom, pw.get()))
    {
        d2v_psi.clear();
        ModuleBase::timer::end("DFPT_Pert", "apply_d2vnl");
        return;
    }
    const pseudo &ncpp = ucell_->atoms[it].ncpp;
    const bool unsupported = ncpp.tvanp || ncpp.has_so;
    if (any_pw_failure(unsupported, pw.get()))
    {
        ModuleBase::WARNING_QUIT(
            "DFPT_Pert::apply_d2vnl", "DFPT second-order nonlocal potential is implemented "
                                      "for normal-conserving separable pseudopotentials only.");
    }
    const int nh = ncpp.nh;
    check_nl_batch(pw.get(), nh, *pw_wfc_, psi, k_idx);
    const int nbands = psi.get_nbands();

    // projector -> (radial index, m channel) table, matching build_vkb
    std::vector<int> mu_ib;
    std::vector<int> mu_m;
    nl_projector_table(ncpp, nh, mu_ib, mu_m);

    // incoming k basis and outgoing k+q basis projectors (same atom)
    const int npwk = pw_wfc_->npwk[k_idx];
    const std::vector<ModuleBase::Vector3<double>> gk_in = nl_gk_list(*pw_wfc_, k_idx, npwk);
    std::vector<std::vector<std::complex<double>>> vkb_in;
    build_vkb(it, ia, gk_in, vkb_in);
    DFPT_KQ_Basis kq;
    kq.init(pw_wfc_, pw_rho_, q_eff, k_idx);
    const int npwk_kq = kq.get_npwk();
    std::vector<ModuleBase::Vector3<double>> gk_out(npwk_kq);
    for (int igl = 0; igl < npwk_kq; ++igl)
    {
        gk_out[igl] = kq.get_gpluskq(igl);
    }
    std::vector<std::vector<std::complex<double>>> vkb_out;
    build_vkb(it, ia, gk_out, vkb_out);

    d2v_psi.assign(nbands, std::vector<std::complex<double>>(npwk_kq, std::complex<double>(0.0, 0.0)));
    const size_t n_coeffs = d2_terms * nh;
    for (int iband = 0; iband < nbands; ++iband)
    {
        const int first_g = 0;
        const std::complex<double> *psi_g = npwk > 0 ? &psi(k_idx, iband, first_g) : nullptr;
        std::vector<std::complex<double>> becp(n_coeffs);
        for (int nu = 0; nu < nh; ++nu)
        {
            const size_t offset = nu * d2_terms;
            for (int ig = 0; ig < npwk; ++ig)
            {
                const std::complex<double> beta_psi = std::conj(vkb_in[nu][ig]) * psi_g[ig];
                const double kp_da = ucell_->tpiba * gk_in[ig][da];
                const double kp_db = ucell_->tpiba * gk_in[ig][db];
                becp[offset + moment_0] += beta_psi;
                becp[offset + moment_a] += kp_da * beta_psi;
                becp[offset + moment_b] += kp_db * beta_psi;
                becp[offset + moment_ab] += kp_da * kp_db * beta_psi;
            }
        }
        sum_overlaps(becp.data(), becp.size(), pw.get());
        const std::vector<std::complex<double>> dbecp = nl_d_contract(ncpp, mu_ib, mu_m, d2_terms, becp);
        // chi(G'') = sum_mu vkb_out,mu [ -kq_da kq_db d0 - dab
        //                              + kq_da db_ + kq_db da_ ]_mu
        // QE ground truth (dynmat_us.f90 + phq_init.f90): the KB second-order
        // term pairs gammap (integer-G (k+G)_da(k+G)_db derivative of beta)
        // with becp1 = <beta_k|psi_k> and the same-atom alphap_a* alphap_b
        // middle product; everything is built at k with integer-G momentum
        // factors, so the caller passes q_eff = 0 and the kernel is
        // q-independent for every q.
        for (int igl = 0; igl < npwk_kq; ++igl)
        {
            const double kq_da = ucell_->tpiba * gk_out[igl][da];
            const double kq_db = ucell_->tpiba * gk_out[igl][db];
            std::complex<double> chi(0.0, 0.0);
            for (int mu = 0; mu < nh; ++mu)
            {
                const size_t offset = mu * d2_terms;
                const std::complex<double> same_side =
                    -kq_da * kq_db * dbecp[offset + moment_0] - dbecp[offset + moment_ab];
                const std::complex<double> opposite_sides =
                    kq_da * dbecp[offset + moment_b] + kq_db * dbecp[offset + moment_a];
                chi += vkb_out[mu][igl] * same_side;
                chi += vkb_out[mu][igl] * opposite_sides;
            }
            d2v_psi[iband][igl] = chi;
        }
    }
    ModuleBase::timer::end("DFPT_Pert", "apply_d2vnl");
}

} // namespace ModuleDFPT
