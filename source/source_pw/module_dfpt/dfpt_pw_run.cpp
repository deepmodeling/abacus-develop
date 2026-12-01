// ============================================================
// DFPT_PW::run driver dispatcher implementation with helper
// extraction, moved from dfpt_pw.cpp so the driver TU stays below
// the coding-rule 500-line budget. The helpers mirror Gonze-Lee
// (1992, 1997) order: q0 response -> occ projector -> position legs
// -> e-field SCF -> displacement solves -> 2n+1 assembly -> Born
// charges -> phonon matrix diag + LO-TO.
// ============================================================

#include "dfpt_pw_impl.h"
#include "dfpt_symm.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <algorithm>

namespace ModuleDFPT
{

void DFPT_PW::Impl::run_q0_pre(int q_idx)
{
    // C7 note: the uniform E-field / position-operator responses of the
    // periodic crystal are ill-defined as bare matrix elements, so they
    // are obtained instead as the well-defined periodic commutator
    // [H_SCf, r] (QE dfpt_kernel / dfpt_tetra / dvpsi_e layout). The
    // compute_q0_response kernel stashes the irrep info consumed by the
    // per-direction solves below.
    if (data_.get_compute_q0())
    {
        q0_.compute_q0_response(data_);
    }
    if (wired())
    {
        build_occ_kq(q_idx);
    }
    if (q_idx != 0 || !data_.get_compute_q0() || !wired())
    {
        return;
    }
    // position legs of the screened Born charges: the q = 0 Y solves
    // need the projector just built and must land before the two-pass
    // displacement solves below reuse the shifted-operator context
    solve_pos_resp(q_idx);
    // SCF E-field responses of the dielectric tensor: after the
    // bare Y legs they consume, before the displacement solves
    // reuse the slots; the epsilon contraction runs straight after
    // (QE solve_e -> dielec.f90 order)
    solve_efield_resp(q_idx);
    q0_.compute_eps(wg_, data_);
}

double DFPT_PW::Impl::run_displacement_irrep_pass(int q_idx, int irrep)
{
    // Per-irrep self-consistent outer pass. Ledger semantics (B4): one
    // outer pass solves every displacement to its own convergence
    // (solve_displacement restarts each from a zero input density), and
    // the pass residual is the worst final displacement residual. An
    // unconverged pass therefore re-runs the full solve, bounded by
    // max_iter_ outer passes.
    if (!wired())
    {
        // design-phase skeleton: no bases wired, converge at once
        data_.add_residual(q_idx, irrep, 0.0);
        data_.set_converged(q_idx, irrep, true);
        return 0.0;
    }
    const int nat = ucell_->nat;
    // two passes over the 3N displacement basis: first solve every
    // displacement to convergence (the 2n+1 accumulation of
    // displacement b needs the converged dpsi AND screened potential
    // of every column displacement a), then run the 2n+1 accumulation
    // for each
    //
    // symmetry-reduced response path (B2 / NS-1): under symmetry=1 the
    // plain IBZ weighted sums of the displacements miss the star
    // contributions, so the displacement loop runs as an OUTER MODE SCF:
    // every round solves all displacements (restarted from the projected
    // screening potentials), the converged density responses are jointly
    // projected through project_drho_modes (P(A) = F, the group-theoretic
    // identity of the plain IBZ sums), and the projected responses
    // rebuild the screening-potential seeds for the next round until the
    // orbit vector is stable. The nlcc dvxc table and the 2n+1
    // accumulation below the loop are shared verbatim: the stashes carry
    // the last round's (projected-seeded) converged responses. The nosym
    // path stays bit-identical (empty seeds keep the zero starts).
    bool orbit_mode = (q_idx == 0 && ModuleSymmetry::Symmetry::symm_flag == 1 && ucell_->symm.nrotk > 1);
    if (orbit_mode && !init_orbit_projection())
    {
        orbit_mode = false; // graceful degradation to the nosym path
    }
    std::vector<std::vector<std::complex<double>>> v_sc_seeds;
    if (orbit_mode)
    {
        v_sc_seeds.assign(3 * nat, std::vector<std::complex<double>>());
    }
    const double outer_thr = 1.0e-10; ///< empirical parameter: orbit-vector stability threshold
    const int outer_max = 20;
    bool orbit_stable = false;
    int orbit_round = 0;
    double worst = 0.0;
    const int max_iter_saved = max_iter_;
    for (; orbit_mode ? (!orbit_stable && orbit_round < outer_max) : false; ++orbit_round)
    {
        // round 0 solves every displacement to its own convergence (the
        // plain IBZ fixed point); later rounds FREEZE the screening
        // potential at the projected seed and run a single Sternheimer
        // pass per displacement, so the fixed-point map the outer loop
        // converges is v_sc = K(P(dpsi(v_sc))) -- the projected orbit
        // SCF. Without the freeze the inner solver converges back to
        // the unprojected fixed point regardless of the seed (the map
        // is contractive around a unique fixed point), which the
        // round-invariant |P(A)-A| diagnostic exposed.
        if (orbit_mode && orbit_round > 0)
        {
            max_iter_ = 1;
        }
        worst = 0.0;
        for (int iat = 0; iat < nat; ++iat)
        {
            for (int idir = 0; idir < 3; ++idir)
            {
                const int mode = 3 * iat + idir;
                const std::vector<std::complex<double>> &seed =
                    (orbit_mode && orbit_round > 0) ? v_sc_seeds[mode] : std::vector<std::complex<double>>();
                const double residual = solve_displacement(q_idx, iat, idir, seed);
                worst = std::max(worst, residual);
            }
        }
        if (orbit_mode)
        {
            max_iter_ = max_iter_saved;
        }
        if (!orbit_mode)
        {
            break;
        }
        // joint projection of the converged density responses
        const int nmodes = 3 * nat;
        std::vector<std::vector<std::complex<double>>> modes_in(nmodes);
        for (int m = 0; m < nmodes; ++m)
        {
            modes_in[m] = data_.get_drho_disp(m / 3, m % 3);
        }
        std::vector<std::vector<std::complex<double>>> modes_out;
        project_drho_modes(
            modes_in, orbit_ops_, modes_out, orbit_ixyz2ipw_.data(), pw_rho_->nx, pw_rho_->ny, pw_rho_->nz,
            pw_rho_->fftnx, pw_rho_->fftny, pw_rho_->fftnz);
        // rebuild the screening potentials from the projected responses
        // and measure the orbit-vector change against the previous round
        const ModuleBase::Vector3<double> q_cart_outer = data_.get_qvec(q_idx) * ucell_->G;
        double change = 0.0;
        double norm = 0.0;
        const int nrxx = pw_rho_->nrxx;
        for (int m = 0; m < nmodes; ++m)
        {
            std::vector<std::complex<double>> v_sc_new_r;
            assemble_v_sc(q_idx, q_cart_outer, modes_out[m], v_sc_new_r);
            if (orbit_round > 0)
            {
                for (int ir = 0; ir < nrxx; ++ir)
                {
                    change += std::norm(v_sc_new_r[ir] - v_sc_seeds[m][ir]);
                    norm += std::norm(v_sc_seeds[m][ir]);
                }
            }
            // outer relaxation (Picard with the input mixing beta):
            // the frozen-round map converges slowly without damping
            if (orbit_round == 0)
            {
                v_sc_seeds[m] = v_sc_new_r;
            }
            else
            {
                const double beta = mix_beta_;
                for (int ir = 0; ir < nrxx; ++ir)
                {
                    v_sc_seeds[m][ir] = (1.0 - beta) * v_sc_seeds[m][ir] + beta * v_sc_new_r[ir];
                }
            }
        }
        orbit_stable = (orbit_round > 0) && (change <= outer_thr * std::max(norm, 1.0));
        if (orbit_round + 1 == outer_max && !orbit_stable)
        {
            std::ostringstream oss;
            oss << "the displacement orbit projection did not stabilize within " << outer_max
                << " outer rounds (last change " << std::scientific << change << " vs threshold " << outer_thr
                << " x norm); proceeding with the last projected potentials";
            ModuleBase::WARNING("DFPT_PW::run_displacement_irrep_pass", oss.str());
            orbit_stable = true;
        }
    }
    if (orbit_mode)
    {
        // the orbit projection converged (or hit the round cap with a
        // warning): the irrep is converged for the outer ledger. This
        // early return also BYPASSES the tail's worst < conv_thr ledger
        // update, which would otherwise overwrite the flag with false
        // (the frozen rounds report O(1) residuals by construction) and
        // re-arm the run() while-loop -- the 100x re-entry blowup this
        // branch replaced. The 2n+1 accumulation below still runs: the
        // orbit path jumps directly to it after the stash overlay.
        data_.set_converged(q_idx, irrep, true);
    }
    if (!orbit_mode)
    {
        // nosym path: the original single pass over the 3N basis
        worst = 0.0;
        for (int iat = 0; iat < nat; ++iat)
        {
            for (int idir = 0; idir < 3; ++idir)
            {
                const double residual = solve_displacement(q_idx, iat, idir);
                worst = std::max(worst, residual);
            }
        }
    }
    // nlcc: the 2n+1 kernel term needs the first-order XC potential of
    // each displacement's TOTAL response (valence + core). Precompute the
    // nlcc flag once per pass; the per-displacement core response is
    // recomputed here because the working drhoc slot holds the LAST
    // solved displacement, and the valence response comes from the
    // per-displacement stash.
    bool nlcc_any = false;
    for (int it = 0; it < ucell_->ntype; ++it)
    {
        if (ucell_->atoms[it].ncpp.nlcc)
        {
            nlcc_any = true;
            break;
        }
    }
    const int npw = pw_rho_->npw;
    const int nrxx = pw_rho_->nrxx;
    const ModuleBase::Vector3<double> q_cart = data_.get_qvec(q_idx) * ucell_->G;
    // per-q table of f_xc.(drho_val + drhoc) for every displacement slot:
    // the total-response first-order XC potential that the Hermitized
    // kernel term contracts against the core responses (QE dynmat_nlcc
    // semantics; built once, before the accumulation pass)
    std::vector<std::vector<std::complex<double>>> dvxc_core;
    if (nlcc_any && xc_ != nullptr)
    {
        // fill EVERY displacement slot: the kernel term X(i,j) contracts
        // the row's dvaux with the COLUMN's core response, so rows of
        // non-nlcc atoms need their dvaux too (f_xc applied to their
        // valence response alone -- they have no core piece). Leaving
        // their slots empty silently dropped the entire X(N,B) cross
        // block (the dominant mixed piece for a B-N cell).
        dvxc_core.resize(3 * nat);
        std::vector<std::complex<double>> drhoc_g;
        for (int iat = 0; iat < nat; ++iat)
        {
            const bool iat_nlcc = ucell_->atoms[ucell_->iat2it[iat]].ncpp.nlcc;
            for (int idir = 0; idir < 3; ++idir)
            {
                std::vector<std::complex<double>> a_r(nrxx, std::complex<double>(0.0, 0.0));
                if (iat_nlcc)
                {
                    rho_.compute_drhoc_g(*ucell_, iat, idir, q_cart, drhoc_g);
                    if (static_cast<int>(drhoc_g.size()) == npw)
                    {
                        pw_rho_->recip2real(drhoc_g.data(), a_r.data());
                    }
                }
                // add the stashed converged valence response of this
                // displacement (the working slots hold the last one)
                const std::vector<std::complex<double>> drho_a_g = data_.get_drho_disp(iat, idir);
                if (static_cast<int>(drho_a_g.size()) == npw)
                {
                    std::vector<std::complex<double>> dval_r(nrxx);
                    pw_rho_->recip2real(drho_a_g.data(), dval_r.data());
                    for (int ir = 0; ir < nrxx; ++ir)
                    {
                        a_r[ir] += dval_r[ir];
                    }
                }
                xc_->set_context(q_cart);
                xc_->apply(a_r, dvxc_core[3 * iat + idir]);
            }
        }
        phon_.set_dvxc_core_table(&dvxc_core);
    }
    for (int iat = 0; iat < nat; ++iat)
    {
        for (int idir = 0; idir < 3; ++idir)
        {
            std::vector<std::complex<double>> dvxc_r;
            if (nlcc_any && xc_ != nullptr)
            {
                const int slot = 3 * iat + idir;
                if (slot < static_cast<int>(dvxc_core.size()) && static_cast<int>(dvxc_core[slot].size()) == nrxx)
                {
                    dvxc_r = dvxc_core[slot];
                }
            }
            // 2n+1 accumulation of this converged displacement
            phon_.accumulate_electron(q_idx, iat, idir, gs_psi_, wg_, data_, dvxc_r);
        }
    }
    data_.add_residual(q_idx, irrep, worst);
    // orbit mode: the outer projection converged by its own criterion
    // (or hit the round cap), so the ledger flag stays true regardless
    // of worst -- the frozen rounds report O(1) residuals by
    // construction. nosym: the original residual criterion.
    if (orbit_mode)
    {
        data_.set_converged(q_idx, irrep, true);
    }
    else
    {
        data_.set_converged(q_idx, irrep, worst < data_.get_conv_thr());
    }
    return worst;
}

void DFPT_PW::Impl::run_q0_post(int q_idx)
{
    // Screened Born charges: the Gonze-Lee 2n+1 form consumes the
    // converged (screened) dpsi of every q = 0 displacement stashed by
    // solve_displacement, so it must run after the two-pass solves
    // above and before the LO-TO term below consumes it.
    if (q_idx != 0 || !data_.get_compute_q0() || !wired())
    {
        return;
    }
    q0_.compute_born(gs_psi_, wg_, eig_, data_);
    symmetrize_q0_tensors();
}

void DFPT_PW::Impl::symmetrize_q0_tensors()
{
    ModuleBase::TITLE("DFPT_PW", "symmetrize_q0_tensors");
    ModuleBase::timer::start("DFPT_PW", "symmetrize_q0_tensors");
    // QE symme.f90 semantics: the projection runs only when a nontrivial
    // crystal point group was analyzed (IF (nsym == 1) RETURN); under
    // symmetry -1 the raw tensors stay untouched and visible.
    if (ModuleSymmetry::Symmetry::symm_flag != 1 || ucell_->symm.nrotk <= 1)
    {
        ModuleBase::timer::end("DFPT_PW", "symmetrize_q0_tensors");
        return;
    }
    // cartesian images of the fractional operations, following the
    // symmetrize_mat3 construction (R = latvec^-1 G latvec); the group
    // average is immune to the forward/backward convention because the
    // cartesian images of a point group are orthogonal
    std::vector<ModuleBase::Matrix3> rot_carts;
    rot_carts.reserve(ucell_->symm.nrotk);
    const ModuleBase::Matrix3 lat = ucell_->latvec;
    const ModuleBase::Matrix3 inv_lat = lat.Inverse();
    for (int isym = 0; isym < ucell_->symm.nrotk; ++isym)
    {
        rot_carts.push_back(inv_lat * ucell_->symm.gmatrix[isym] * lat);
    }
    // per-operation atom images from the symmetry module
    std::vector<std::vector<int>> atom_images(ucell_->symm.nrotk);
    for (int isym = 0; isym < ucell_->symm.nrotk; ++isym)
    {
        atom_images[isym].resize(ucell_->nat);
        for (int iat = 0; iat < ucell_->nat; ++iat)
        {
            atom_images[isym][iat] = ucell_->symm.get_rotated_atom(isym, iat);
        }
    }
    // dielectric tensor
    ModuleBase::matrix eps = data_.get_dielectric();
    if (eps.nr == 3 && eps.nc == 3)
    {
        symmetrize_tensor3(rot_carts, eps);
        data_.set_dielectric(eps);
    }
    // Born charges (audit print of the raw values before the projection)
    std::vector<ModuleBase::matrix> borns(ucell_->nat, ModuleBase::matrix(3, 3, true));
    bool has_born = false;
    for (int iat = 0; iat < ucell_->nat; ++iat)
    {
        const ModuleBase::matrix za = data_.get_born(iat);
        if (za.nr == 3 && za.nc == 3)
        {
            borns[iat] = za;
            has_born = true;
        }
    }
    if (has_born)
    {
        std::cout << " DFPT raw (unsymmetrized) Born effective charges:" << std::endl;
        for (int iat = 0; iat < ucell_->nat; ++iat)
        {
            std::cout << "  atom " << iat << ": " << borns[iat](0, 0) << " " << borns[iat](0, 1) << " "
                      << borns[iat](0, 2) << " / " << borns[iat](1, 0) << " " << borns[iat](1, 1) << " "
                      << borns[iat](1, 2) << " / " << borns[iat](2, 0) << " " << borns[iat](2, 1) << " "
                      << borns[iat](2, 2) << std::endl;
        }
        symmetrize_born(rot_carts, atom_images, borns);
        for (int iat = 0; iat < ucell_->nat; ++iat)
        {
            data_.set_born(iat, borns[iat]);
        }
    }
    ModuleBase::timer::end("DFPT_PW", "symmetrize_q0_tensors");
}

bool DFPT_PW::Impl::init_orbit_projection()
{
    ModuleBase::TITLE("DFPT_PW", "init_orbit_projection");
    ModuleBase::timer::start("DFPT_PW", "init_orbit_projection");
    if (orbit_ready_)
    {
        ModuleBase::timer::end("DFPT_PW", "init_orbit_projection");
        return true;
    }
    const int nat = ucell_->nat;
    // the mode-image table: every space-group operation's action on the
    // 3N displacement basis (atom image + rotated direction)
    std::vector<std::vector<int>> atom_images(ucell_->symm.nrotk);
    for (int isym = 0; isym < ucell_->symm.nrotk; ++isym)
    {
        atom_images[isym].resize(nat);
        for (int iat = 0; iat < nat; ++iat)
        {
            atom_images[isym][iat] = ucell_->symm.get_rotated_atom(isym, iat);
        }
    }
    orbit_ops_ = build_mode_images(
        ucell_->latvec, ucell_->symm.gmatrix, ucell_->symm.gtrans, atom_images, ucell_->symm.nrotk, nat);
    if (orbit_ops_.empty())
    {
        ModuleBase::WARNING("DFPT_PW::init_orbit_projection", "mode-image table construction failed");
        ModuleBase::timer::end("DFPT_PW", "init_orbit_projection");
        return false;
    }
    // the FFT-grid -> G-list map (the rhog_symmetry caller pattern,
    // serial only, matching the DFPT path)
    orbit_ixyz2ipw_.assign(pw_rho_->fftnxyz, -1);
    for (int ig = 0; ig < pw_rho_->npw; ++ig)
    {
        const int isz = pw_rho_->ig2isz[ig];
        const int iz = isz % pw_rho_->nz;
        const int is = isz / pw_rho_->nz;
        const int ixy = pw_rho_->is2fftixy[is];
        const int ix = ixy / pw_rho_->fftny;
        const int iy = ixy % pw_rho_->fftny;
        orbit_ixyz2ipw_[(ix * pw_rho_->fftny + iy) * pw_rho_->fftnz + iz] = ig;
    }
    orbit_ready_ = true;
    ModuleBase::timer::end("DFPT_PW", "init_orbit_projection");
    return true;
}

void DFPT_PW::Impl::run_assemble(int q_idx)
{
    phon_.assemble(q_idx, data_);
    // translational sum-rule audit of the raw Gamma matrix (acoustic-branch
    // diagnostics; the loto-corrected matrix is audited separately below).
    // The raw audit does not consume frequencies, so the ordinary
    // eigensolve runs once after any applicable ASR correction
    if (asr_type_ != "no")
    {
        phon_.audit_asr("raw", q_idx, data_);
        // enforce the sum rule on the raw matrix (with the Z* sum rule),
        // diagonalize once and audit; the LO-TO term below then consumes
        // the corrected Born charges (QE dynmat set_asr order)
        phon_.apply_asr(asr_type_, q_idx, data_);
        phon_.diagonalize(q_idx, data_);
        phon_.audit_asr("asr", q_idx, data_);
    }
    else
    {
        phon_.diagonalize(q_idx, data_);
        phon_.audit_asr("raw", q_idx, data_);
    }
    if (q_idx != 0 || !data_.get_loto())
    {
        return;
    }
    // non-analytic LO-TO correction along the data-layer direction
    // (default isotropic (1,1,1)/sqrt(3) for cubic crystals;
    // set_loto_dir overrides, e.g. per irrep direction in stage A)
    phon_.add_loto(data_.get_loto_dir(), data_);
    phon_.diagonalize_loto(data_);
    phon_.audit_asr("loto", q_idx, data_);
}

void DFPT_PW::run()
{
    ModuleBase::TITLE("DFPT_PW", "run");
    ModuleBase::timer::start("DFPT_PW", "run");
    const int nq = pimpl_->qlist_.get_nq();
    for (int q_idx = 0; q_idx < nq; ++q_idx)
    {
        pimpl_->run_q0_pre(q_idx);

        const int nirr = pimpl_->data_.get_nirr(q_idx);
        for (int irrep = 0; irrep < nirr; ++irrep)
        {
            pimpl_->data_.set_converged(q_idx, irrep, false);
            pimpl_->data_.set_current_iter(q_idx, irrep, 0);
            while (!pimpl_->data_.get_converged(q_idx, irrep) &&
                   pimpl_->data_.get_current_iter(q_idx, irrep) < pimpl_->max_iter_)
            {
                pimpl_->run_displacement_irrep_pass(q_idx, irrep);
                pimpl_->data_.set_current_iter(q_idx, irrep, pimpl_->data_.get_current_iter(q_idx, irrep) + 1);
            }
        }

        pimpl_->run_q0_post(q_idx);
        pimpl_->run_assemble(q_idx);
    }
    ModuleBase::timer::end("DFPT_PW", "run");
}

} // namespace ModuleDFPT
