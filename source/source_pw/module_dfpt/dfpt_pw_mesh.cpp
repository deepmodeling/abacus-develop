// Per-q response states are rebuilt on the chosen unitary little-group
// representatives, the full mesh or the supplied weighted k list.
#include "dfpt_pw_impl.h"

#include "dfpt_nscf.h"
#include "dfpt_validation.h"
#include "source_basis/module_pw/pw_basis_k.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

namespace ModuleDFPT
{
namespace
{
std::string diagonalize_response(
    DFPT_HamiltShift &hamiltonian,
    double tpiba2,
    int nbands,
    int nocc,
    double threshold,
    std::vector<std::vector<std::complex<double>>> &states,
    std::vector<double> &energies)
{
    const DFPT_KQ_Basis &basis = hamiltonian.basis();
    const int size = basis.get_npwk();
    const int wanted = response_band_count(nbands, nocc, size);
    if (wanted == 0)
    {
        return "response basis cannot hold all occupied states";
    }
    std::vector<double> preconditioner(size);
    for (int ig = 0; ig < size; ++ig)
    {
        preconditioner[ig] = basis.get_gk2(ig) * tpiba2 + 0.1;
    }
    const int max_iter = 200;
    const int status =
        DFPT_NSCF::lowest_eigpairs(hamiltonian, preconditioner, wanted, max_iter, threshold, states, energies);
    if (status != 0)
    {
        return "per-q response NSCF did not converge";
    }
    return {};
}
} // namespace

QResponsePlan DFPT_PW::Impl::make_response_plan(int q_idx) const
{
    QResponseGeometry geometry;
    geometry.lattice = ucell_->latvec;
    geometry.q = data_.get_qvec(q_idx);
    geometry.full_mesh = full_kmesh_fractional_;
    geometry.fft_grid[0] = pw_rho_->nx;
    geometry.fft_grid[1] = pw_rho_->ny;
    geometry.fft_grid[2] = pw_rho_->nz;
    geometry.valence_response_cutoff = 4.0 * ecutwfc_ / ucell_->tpiba2;
    for (int atom = 0; atom < ucell_->nat; ++atom)
    {
        const int type = ucell_->iat2it[atom];
        const int index = ucell_->iat2ia[atom];
        geometry.positions.push_back(ucell_->atoms[type].taud[index]);
    }
    const int nops = ModuleSymmetry::Symmetry::symm_flag == 1 ? ucell_->symm.nrotk : 0;
    std::vector<std::vector<int>> images(nops, std::vector<int>(ucell_->nat));
    for (int op = 0; op < nops; ++op)
    {
        for (int atom = 0; atom < ucell_->nat; ++atom)
        {
            images[op][atom] = ucell_->symm.get_rotated_atom(op, atom);
        }
    }
    geometry.space_group =
        build_mode_images(ucell_->latvec, ucell_->symm.gmatrix, ucell_->symm.gtrans, images, nops, ucell_->nat);
    for (int ig = 0; ig < pw_rho_->npw; ++ig)
    {
        const int isz = pw_rho_->ig2isz[ig];
        const int iz = isz % pw_rho_->nz;
        const int is = isz / pw_rho_->nz;
        const int ixy = pw_rho_->is2fftixy[is];
        const int ix = ixy / pw_rho_->fftny;
        const int iy = ixy % pw_rho_->fftny;
        const int x = ix > pw_rho_->nx / 2 ? ix - pw_rho_->nx : ix;
        const int y = iy > pw_rho_->ny / 2 ? iy - pw_rho_->ny : iy;
        const int z = iz > pw_rho_->nz / 2 ? iz - pw_rho_->nz : iz;
        geometry.rho_millers.push_back(ModuleBase::Vector3<int>(x, y, z));
    }
    QResponsePlan kq_orbits = make_q_response_plan(geometry);
    if (ModuleSymmetry::Symmetry::symm_flag != 1)
    {
        kq_orbits.fallback_reason = "spatial response symmetry disabled; full response mesh";
    }
    return kq_orbits;
}

void DFPT_PW::Impl::init_mp_basis(const QResponsePlan &kq_orbits, ModulePW::PW_Basis_K &mp_basis) const
{
#ifdef __MPI
    mp_basis.initmpi(pw_rho_->poolnproc, pw_rho_->poolrank, pw_rho_->pool_world);
#endif
    std::vector<ModuleBase::Vector3<double>> k_frac;
    for (const KQPair &kq_pair : kq_orbits.pairs)
    {
        ModuleBase::Vector3<double> folded_k = kq_pair.k_frac;
        for (int direction = 0; direction < 3; ++direction)
        {
            const double shifted_k = folded_k[direction] + 0.5;
            folded_k[direction] -= std::floor(shifted_k);
        }
        k_frac.push_back(folded_k);
    }
    const int nk = static_cast<int>(k_frac.size());
    mp_basis.initgrids(ucell_->lat0, ucell_->latvec, pw_rho_->nx, pw_rho_->ny, pw_rho_->nz);
    ModuleBase::Vector3<double> *const k_coords = k_frac.data();
    const bool gamma_only = false;
    mp_basis.initparameters(gamma_only, ecutwfc_, nk, k_coords);
    mp_basis.setuptransform();
    mp_basis.collect_local_pw();
}

void DFPT_PW::Impl::bind_resp_basis(ModulePW::PW_Basis_K *wfc_basis, double core_ggecut)
{
    pw_wfc_ = wfc_basis;
    pert_.init(*ucell_, pw_rho_, wfc_basis, *sf_);
    std::string density_mixing = mix_type_;
    if (mix_type_ == "v_sc_plain")
    {
        density_mixing = "rho_plain";
    }
    else if (mix_type_ == "v_sc_broyden")
    {
        density_mixing = "rho_broyden";
    }
    const DFPT_Rho::Config config = {
        1, pw_rho_->nrxx, pw_rho_, wfc_basis, ucell_->G, density_mixing, mix_beta_, kerker_a2_, broyden_ndim_};
    rho_.init(config, core_ggecut);
    phon_.init(*ucell_, pw_rho_, &pert_);
    hamilt_.reset(new DFPT_HamiltShift(*ucell_, pw_rho_, wfc_basis, veff_r_, &pert_));
    last_q_ = -1;
    last_ik_ = -1;
}

DFPT_PW::ResponseResult DFPT_PW::Impl::build_response_states(
    int q_idx,
    const QResponsePlan *kq_orbits,
    int nbands,
    int nocc,
    const std::vector<int> &npw_by_k)
{
    const int nk = pw_wfc_->nks;
    const int npwk = pw_wfc_->npwk_max;
    const bool k_first = true;
    psi::Psi<std::complex<double>> psi_k_g(nk, nbands, npwk, npw_by_k, k_first);
    psi_k_g.zero_out();
    ModuleBase::matrix eig_k_ry(nk, nbands);
    std::vector<std::vector<double>> response_spectra;
    occ_kq_.assign(nk, std::vector<std::vector<std::complex<double>>>());
    eig_kq_.assign(nk, std::vector<double>());
    const double response_threshold = data_.get_lin_conv_thr() * 0.1;
    const double threshold = std::min(1e-10, response_threshold);
    const ModuleBase::Vector3<double> zero;
    const ModuleBase::Vector3<double> q_cart = data_.get_qvec(q_idx) * ucell_->G;
    for (int ik = 0; ik < nk; ++ik)
    {
        hamilt_->set_context(zero, ik);
        hamilt_->set_shift(0.0);
        std::vector<std::vector<std::complex<double>>> occupied;
        std::vector<double> eigenvalues;
        const std::string k_error =
            diagonalize_response(*hamilt_, ucell_->tpiba2, nbands, nocc, threshold, occupied, eigenvalues);
        if (!k_error.empty())
        {
            const std::string reason = "DFPT response failure: stage=nscf leg=k q_index=" + std::to_string(q_idx) +
                                       " k_index=" + std::to_string(ik) + " " + k_error;
            return ResponseResult::failure(reason);
        }
        response_spectra.push_back(eigenvalues);
        const int computed_k = static_cast<int>(eigenvalues.size());
        for (int band = 0; band < computed_k; ++band)
        {
            eig_k_ry(ik, band) = eigenvalues[band];
            for (int ig = 0; ig < pw_wfc_->npwk[ik]; ++ig)
            {
                psi_k_g(ik, band, ig) = occupied[band][ig];
            }
        }
        hamilt_->set_context(q_cart, ik);
        hamilt_->set_shift(0.0);
        const std::string kq_error =
            diagonalize_response(*hamilt_, ucell_->tpiba2, nbands, nocc, threshold, occupied, eigenvalues);
        if (!kq_error.empty())
        {
            const std::string reason = "DFPT response failure: stage=nscf leg=kq q_index=" + std::to_string(q_idx) +
                                       " k_index=" + std::to_string(ik) + " " + kq_error;
            return ResponseResult::failure(reason);
        }
        response_spectra.push_back(eigenvalues);
        for (int band = 0; band < nocc; ++band)
        {
            occ_kq_[ik].push_back(occupied[band]);
            eig_kq_[ik].push_back(eigenvalues[band]);
        }
    }
    const std::string error = response_spectrum_error(response_spectra, nocc);
    if (!error.empty())
    {
        const std::string reason =
            "DFPT response failure: stage=spectrum q_index=" + std::to_string(q_idx) + " " + error;
        return ResponseResult::failure(reason);
    }
    gs_psi_ = psi_k_g;
    if (kq_orbits != nullptr)
    {
        wg_.create(nk, nbands);
        for (int ik = 0; ik < nk; ++ik)
        {
            const double spin_factor = 2.0;
            const double band_weight = spin_factor * kq_orbits->pairs[ik].orbit_size / kq_orbits->full_mesh_size;
            for (int band = 0; band < nocc; ++band)
            {
                wg_(ik, band) = band_weight;
            }
        }
    }
    eig_ = eig_k_ry;
    last_q_ = q_idx;
    last_ik_ = -1;
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::Impl::run_non_gamma(int q_idx)
{
    data_.clear_q_resp();
    ModulePW::PW_Basis_K *const original_basis = pw_wfc_;
    ModulePW::PW_Basis *const original_rho = pw_rho_;
    const psi::Psi<std::complex<double>> original_states = gs_psi_;
    const ModuleBase::matrix original_weights = wg_;
    const ModuleBase::matrix original_energies = eig_;
    const int nbands = gs_psi_.get_nbands();
    const int nocc = occupied_band_count(0);
    // The GS smooth rho sphere is fixed at 4*ecutwfc even if ecutrho is
    // larger. A q-shifted density sphere is not closed in it. Use the
    // complete shared FFT grid for every finite-q response.
    ModulePW::PW_Basis response_rho;
#ifdef __MPI
    response_rho.initmpi(original_rho->poolnproc, original_rho->poolrank, original_rho->pool_world);
#endif
    const bool full_pw = true;
    response_rho.setfullpw(full_pw);
    response_rho.initgrids(ucell_->lat0, ucell_->latvec, original_rho->nx, original_rho->ny, original_rho->nz);
    const double density_cutoff = 4.0 * ecutwfc_;
    response_rho.initparameters(false, density_cutoff);
    response_rho.setuptransform();
    response_rho.collect_local_pw();
    pw_rho_ = &response_rho;
    // Explicit lists keep their order, basis and supplied quadrature weights.
    ModulePW::PW_Basis_K mp_basis;
    ModulePW::PW_Basis_K *wfc_basis = original_basis;
    QResponsePlan kq_orbits;
    const QResponsePlan *mesh_orbits = nullptr;
    if (!full_kmesh_fractional_.empty())
    {
        kq_orbits = make_response_plan(q_idx);
        if (kq_orbits.pairs.empty())
        {
            pw_rho_ = original_rho;
            return ResponseResult::failure("missing full uniform response k mesh");
        }
        init_mp_basis(kq_orbits, mp_basis);
        wfc_basis = &mp_basis;
        mesh_orbits = &kq_orbits;
        std::cout << " DFPT response q #" << q_idx << ": " << wfc_basis->nks << "/" << kq_orbits.full_mesh_size
                  << " k pairs, " << kq_orbits.ops.size() << " unitary operations" << std::endl;
        if (!kq_orbits.fallback_reason.empty())
        {
            std::cout << " DFPT full response mesh: " << kq_orbits.fallback_reason << std::endl;
        }
    }
    // The FFT box expands the valence representation. The model core keeps
    // the actual ground-state cutoff, including any grid limitation.
    bind_resp_basis(wfc_basis, original_rho->ggecut);
    // Psi borrows these counts until the original states have been restored.
    const int *const npw_begin = wfc_basis->npwk;
    const int *const npw_end = npw_begin + wfc_basis->nks;
    const std::vector<int> npw_by_k(npw_begin, npw_end);
    ResponseResult q_status = build_response_states(q_idx, mesh_orbits, nbands, nocc, npw_by_k);
    if (q_status.ok)
    {
        q_status = run_prepared_q(q_idx, mesh_orbits);
    }
    // Restore every borrowed ground-state object before the per-q basis expires.
    gs_psi_ = original_states;
    wg_ = original_weights;
    eig_ = original_energies;
    pw_rho_ = original_rho;
    bind_resp_basis(original_basis, DFPT_Rho::basis_only);
    return q_status;
}
} // namespace ModuleDFPT
