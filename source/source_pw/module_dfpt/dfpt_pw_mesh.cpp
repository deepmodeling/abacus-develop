// Per-q response states are rebuilt on the chosen magnetic little-group
// representatives (or the actual full mesh). Gamma keeps the original GS.
#include "dfpt_pw_impl.h"

#include "dfpt_nscf.h"
#include "dfpt_validation.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_pw/pw_basis_k.h"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace ModuleDFPT
{
namespace
{
void diagonalize_response(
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
        ModuleBase::WARNING_QUIT("DFPT_PW::build_response_states", "per-q response NSCF did not converge");
    }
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
    const int symmetry_mode = ModuleSymmetry::Symmetry::symm_flag;
    const int nops = symmetry_mode == 1 ? ucell_->symm.nrotk : 0;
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
    if (symmetry_mode != 1)
    {
        // Modes -1 and 0 both have the identity spatial action. Only
        // mode 0 permits its antiunitary partner when it preserves q.
        ModeOpImage identity;
        identity.kg = ModuleBase::Matrix3();
        identity.rot_cart = ModuleBase::Matrix3();
        identity.image_atom.resize(ucell_->nat);
        for (int atom = 0; atom < ucell_->nat; ++atom)
        {
            identity.image_atom[atom] = atom;
        }
        geometry.space_group.assign(1, identity);
    }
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
    const bool include_time_reversal = symmetry_mode != -1;
    QResponsePlan plan = make_q_response_plan(geometry, include_time_reversal);
    if (symmetry_mode == -1)
    {
        plan.fallback_reason = "response symmetry disabled; full response mesh";
    }
    return plan;
}

void DFPT_PW::Impl::bind_response_basis(ModulePW::PW_Basis_K *basis)
{
    pw_wfc_ = basis;
    pert_.init(*ucell_, pw_rho_, basis, *sf_);
    std::string density_mixing = mix_type_;
    if (mix_type_ == "v_sc_plain")
    {
        density_mixing = "rho_plain";
    }
    else if (mix_type_ == "v_sc_broyden")
    {
        density_mixing = "rho_broyden";
    }
    rho_.init({1, pw_rho_->nrxx, pw_rho_, basis, ucell_->G, density_mixing, mix_beta_, kerker_a2_, broyden_ndim_});
    phon_.init(*ucell_, pw_rho_, &pert_);
    hamilt_.reset(new DFPT_HamiltShift(*ucell_, pw_rho_, basis, veff_r_, &pert_));
    last_q_ = -1;
    last_ik_ = -1;
}

void DFPT_PW::Impl::build_response_states(
    int q_idx,
    const QResponsePlan &plan,
    int nbands,
    int nocc,
    const std::vector<int> &plane_wave_counts)
{
    const int nk = static_cast<int>(plan.pairs.size());
    const int npwk = pw_wfc_->npwk_max;
    psi::Psi<std::complex<double>> states(nk, nbands, npwk, plane_wave_counts, true);
    states.zero_out();
    ModuleBase::matrix weights(nk, nbands, true);
    ModuleBase::matrix energies(nk, nbands, true);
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
        diagonalize_response(*hamilt_, ucell_->tpiba2, nbands, nocc, threshold, occupied, eigenvalues);
        response_spectra.push_back(eigenvalues);
        const int computed_k = static_cast<int>(eigenvalues.size());
        for (int band = 0; band < computed_k; ++band)
        {
            energies(ik, band) = eigenvalues[band];
            if (band < nocc)
            {
                weights(ik, band) = 2.0 * plan.pairs[ik].orbit_size / plan.full_mesh_size;
            }
            for (int ig = 0; ig < pw_wfc_->npwk[ik]; ++ig)
            {
                states(ik, band, ig) = occupied[band][ig];
            }
        }
        hamilt_->set_context(q_cart, ik);
        hamilt_->set_shift(0.0);
        diagonalize_response(*hamilt_, ucell_->tpiba2, nbands, nocc, threshold, occupied, eigenvalues);
        response_spectra.push_back(eigenvalues);
        for (int band = 0; band < nocc; ++band)
        {
            occ_kq_[ik].push_back(occupied[band]);
            eig_kq_[ik].push_back(eigenvalues[band]);
        }
    }
    validate_response_spectra(response_spectra, nocc);
    gs_psi_ = states;
    wg_ = weights;
    eig_ = energies;
    last_q_ = q_idx;
    last_ik_ = -1;
}

void DFPT_PW::Impl::run_non_gamma(int q_idx)
{
    ModulePW::PW_Basis_K *const original_basis = pw_wfc_;
    ModulePW::PW_Basis *const original_rho = pw_rho_;
    // The GS smooth rho sphere is fixed at 4*ecutwfc even if ecutrho is
    // larger. A q-shifted density sphere is not closed in it. Use the
    // complete shared FFT grid for every non-Gamma response, including
    // the symmetry -1 baseline.
    ModulePW::PW_Basis response_rho;
#ifdef __MPI
    response_rho.initmpi(original_rho->poolnproc, original_rho->poolrank, original_rho->pool_world);
#endif
    response_rho.setfullpw(true, 0);
    response_rho.initgrids(ucell_->lat0, ucell_->latvec, original_rho->nx, original_rho->ny, original_rho->nz);
    const double density_cutoff = 4.0 * ecutwfc_;
    response_rho.initparameters(false, density_cutoff);
    response_rho.fft_bundle.initfftmode(0);
    response_rho.setuptransform();
    response_rho.collect_local_pw();
    pw_rho_ = &response_rho;
    if (full_kmesh_fractional_.empty())
    {
        // An explicit symmetry -1 list may carry unequal quadrature
        // weights. Keep its states, weights and displacement solver;
        // only replace the truncated response basis on the same grid.
        bind_response_basis(original_basis);
        run_q(q_idx, nullptr);
        pw_rho_ = original_rho;
        bind_response_basis(original_basis);
        return;
    }
    const psi::Psi<std::complex<double>> original_states = gs_psi_;
    const ModuleBase::matrix original_weights = wg_;
    const ModuleBase::matrix original_energies = eig_;
    const int nbands = gs_psi_.get_nbands();
    const int nocc = occupied_band_count(0);
    const QResponsePlan plan = make_response_plan(q_idx);
    ModulePW::PW_Basis_K response_basis;
#ifdef __MPI
    response_basis.initmpi(pw_rho_->poolnproc, pw_rho_->poolrank, pw_rho_->pool_world);
#endif
    std::vector<ModuleBase::Vector3<double>> points;
    for (const KQPair &pair : plan.pairs)
    {
        ModuleBase::Vector3<double> point = pair.k_frac;
        for (int direction = 0; direction < 3; ++direction)
        {
            point[direction] -= std::floor(point[direction] + 0.5);
        }
        points.push_back(point);
    }
    if (points.empty())
    {
        ModuleBase::WARNING_QUIT("DFPT_PW::run_non_gamma", "missing full uniform response k mesh");
    }
    const int nk = static_cast<int>(points.size());
    response_basis.initgrids(ucell_->lat0, ucell_->latvec, pw_rho_->nx, pw_rho_->ny, pw_rho_->nz);
    response_basis.initparameters(false, ecutwfc_, nk, points.data());
    response_basis.fft_bundle.initfftmode(0);
    response_basis.setuptransform();
    response_basis.collect_local_pw();
    // Psi keeps a pointer into these counts; retain them through run_q
    // and restoration of the GS, not just the NSCF construction.
    const std::vector<int> plane_wave_counts(response_basis.npwk, response_basis.npwk + nk);
    bind_response_basis(&response_basis);
    int unitary = 0;
    int antiunitary = 0;
    for (const QModeOp &op : plan.ops)
    {
        unitary += !op.conjugate;
        antiunitary += op.conjugate;
    }
    std::cout << " DFPT response q #" << q_idx << ": " << nk << "/" << plan.full_mesh_size << " k pairs, " << unitary
              << " unitary operations, " << antiunitary << " antiunitary operations" << std::endl;
    if (!plan.fallback_reason.empty())
    {
        std::cout << " DFPT full response mesh: " << plan.fallback_reason << std::endl;
    }
    build_response_states(q_idx, plan, nbands, nocc, plane_wave_counts);
    run_q(q_idx, &plan);
    gs_psi_ = original_states;
    wg_ = original_weights;
    eig_ = original_energies;
    pw_rho_ = original_rho;
    bind_response_basis(original_basis);
}
} // namespace ModuleDFPT
