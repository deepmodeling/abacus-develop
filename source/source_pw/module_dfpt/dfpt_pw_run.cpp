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

void DFPT_PW::Impl::run_q0_pre(int q_idx, const QResponsePlan *plan)
{
    if (plan != nullptr)
    {
        // Non-Gamma k AND k+q legs were built together on the per-q list.
        return;
    }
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

double DFPT_PW::Impl::run_displacement_irrep_pass(int q_idx, int irrep, const QResponsePlan *plan)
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
    // Gamma: solve the entire displacement vector with the density
    // projection INSIDE the SCF map. Wavefunctions keep their GS gauge;
    // their bilinear observables are star-completed before ASR below.
    const ModuleBase::Vector3<double> q_frac = data_.get_qvec(q_idx);
    const bool orbit_mode = plan != nullptr || (q_frac.norm2() < 1.0e-20 && ModuleSymmetry::Symmetry::symm_flag == 1 &&
                                                   ucell_->symm.nrotk > 1);
    double worst = 0.0;
    if (orbit_mode)
    {
        const bool electric_field = false;
        worst = solve_response_orbit(q_idx, electric_field, plan);
    }
    else
    {
        // Preserve the original nosym/non-Gamma solver and summation order.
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
                xc_->apply_in_basis(a_r, dvxc_core[3 * iat + idir], pw_rho_);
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
    data_.set_converged(q_idx, irrep, worst < data_.get_conv_thr());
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
    // The Born helper gathers FROM the forward atom image below, so its
    // Cartesian rotation must be the pullback A^-1 S A = R_forward^T.
    // This is the inverse of the pushforward used by the density/matrix
    // projector. Only inverting BOTH rotations and images preserves the
    // same group average, including non-self-inverse atom permutations.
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

void DFPT_PW::Impl::run_assemble(int q_idx, const QResponsePlan *plan)
{
    phon_.assemble(q_idx, data_);
    if (plan != nullptr && !plan->ops.empty())
    {
        ModuleBase::ComplexMatrix matrix = data_.get_dynmat(q_idx);
        reconstruct_q_matrix(plan->ops, matrix);
        data_.set_dynmat(q_idx, matrix);
        data_.set_dynmat_raw(q_idx, matrix);
    }
    const ModuleBase::Vector3<double> q_frac = data_.get_qvec(q_idx);
    const bool spatial_completion = ModuleSymmetry::Symmetry::symm_flag == 1 && ucell_->symm.nrotk > 1;
    if (wired() && q_frac.norm2() < 1.0e-20 && (spatial_completion || gs_time_reversal_reduced_))
    {
        // Complete the IBZ bilinears with the same mode action used by
        // the SCF projector, before ASR or LO-TO changes the physical
        // matrix. No arbitrary phases or degenerate-band rotations of
        // different k-point wavefunctions enter this contraction.
        std::vector<ModeOpImage> completion_ops = orbit_ops_;
        if (!spatial_completion)
        {
            // C1/TR-only sampling omits -k even though no spatial
            // projection is needed. The Gamma density and E-field
            // contractions already take their Hermitian/real partners;
            // complete this remaining bilinear with (M(k)+M(k)*)/2.
            // Its orbit weight already counts both k points.
            ModeOpImage identity;
            for (int atom = 0; atom < ucell_->nat; ++atom)
            {
                identity.image_atom.push_back(atom);
            }
            completion_ops.assign(1, identity);
        }
        ModuleBase::ComplexMatrix matrix = data_.get_dynmat(q_idx);
        reconstruct_gamma_matrix(completion_ops, matrix);
        data_.set_dynmat(q_idx, matrix);
        data_.set_dynmat_raw(q_idx, matrix);
    }
    finalize_q_matrix(q_idx);
}

void DFPT_PW::Impl::finalize_q_matrix(int q_idx)
{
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

void DFPT_PW::Impl::run_q(int q_idx, const QResponsePlan *plan)
{
    run_q0_pre(q_idx, plan);
    const int nirr = data_.get_nirr(q_idx);
    for (int irrep = 0; irrep < nirr; ++irrep)
    {
        data_.set_converged(q_idx, irrep, false);
        data_.set_current_iter(q_idx, irrep, 0);
        while (!data_.get_converged(q_idx, irrep) && data_.get_current_iter(q_idx, irrep) < max_iter_)
        {
            run_displacement_irrep_pass(q_idx, irrep, plan);
            const int next_iteration = data_.get_current_iter(q_idx, irrep) + 1;
            data_.set_current_iter(q_idx, irrep, next_iteration);
        }
    }
    run_q0_post(q_idx);
    run_assemble(q_idx, plan);
}

void DFPT_PW::run()
{
    ModuleBase::TITLE("DFPT_PW", "run");
    ModuleBase::timer::start("DFPT_PW", "run");
    const int nq = pimpl_->qlist_.get_nq();
    const bool planned = static_cast<int>(pimpl_->q_star_plan_.images.size()) == nq;
    int independent = 0;
    for (int q_idx = 0; q_idx < nq; ++q_idx)
    {
        const int source = planned ? pimpl_->q_star_plan_.images[q_idx].source : q_idx;
        if (source >= 0 && source < q_idx)
        {
            const QStarImage &image = pimpl_->q_star_plan_.images[q_idx];
            ModuleBase::ComplexMatrix matrix = pimpl_->data_.get_dynmat_raw(source);
            const int size = 3 * pimpl_->ucell_->nat;
            if (matrix.nr != size || matrix.nc != size)
            {
                ModuleBase::WARNING_QUIT("DFPT_PW::run", "missing solved q-star source matrix");
            }
            reconstruct_q_star_matrix(image, matrix);
            pimpl_->data_.set_dynmat(q_idx, matrix);
            pimpl_->data_.set_dynmat_raw(q_idx, matrix);
            pimpl_->finalize_q_matrix(q_idx);
            const char *kind = image.operation.conjugate ? "antiunitary" : "unitary";
            std::cout << " DFPT q-star q #" << q_idx << " reconstructed from #" << source << " using " << kind
                      << " operation" << std::endl;
            continue;
        }
        ++independent;
        const ModuleBase::Vector3<double> q = pimpl_->data_.get_qvec(q_idx);
        const bool rebuild = pimpl_->wired() && q.norm2() >= 1e-20;
        if (rebuild)
        {
            pimpl_->run_non_gamma(q_idx);
        }
        else
        {
            pimpl_->run_q(q_idx, nullptr);
        }
    }
    if (planned)
    {
        std::cout << " DFPT q-star: " << independent << "/" << nq << " q points solved" << std::endl;
    }
    ModuleBase::timer::end("DFPT_PW", "run");
}

} // namespace ModuleDFPT
