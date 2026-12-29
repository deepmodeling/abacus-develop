// Solve the polar response and all displacement columns for each q before
// assembling its force constants, Born charges and phonon spectrum.
#include "dfpt_pw_impl.h"
#include "dfpt_symm.h"
#include "dfpt_validation.h"

#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <algorithm>

namespace ModuleDFPT
{

DFPT_PW::ResponseResult DFPT_PW::Impl::run_q0_pre(int q_idx)
{
    if (!wired())
    {
        return ResponseResult::success();
    }
    // The basis is borrowed and polar response can be enabled after init.
    // Check its bounds before the projector first indexes the Gamma states.
    const bool polar = q_idx == 0 && data_.get_compute_q0();
    if (polar && !q0_.valid_basis(wg_, &gs_psi_))
    {
        return ResponseResult::failure("Inconsistent ground-state basis for polar response");
    }
    proj_gamma_occ(q_idx);
    if (!polar)
    {
        return ResponseResult::success();
    }
    // position legs of the screened Born charges: the q = 0 Y solves
    // need the projector just built and must land before the two-pass
    // displacement solves below reuse the shifted-operator context
    const ResponseResult position = solve_pos_resp(q_idx);
    if (!position.ok)
    {
        return position;
    }
    // SCF E-field responses of the dielectric tensor: after the
    // bare Y legs they consume, before the displacement solves
    // reuse the slots; the epsilon contraction runs straight after
    // (QE solve_e -> dielec.f90 order)
    const ResponseResult field = solve_efield_resp(q_idx);
    if (!field.ok)
    {
        return field;
    }
    if (!q0_.compute_eps(wg_, data_))
    {
        return ResponseResult::failure("Incomplete or nonfinite dielectric response");
    }
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::Impl::run_displacement_irrep_pass(int q_idx, int irrep, const QResponsePlan *kq_orbits)
{
    // Each solve owns its iteration budget. A failed column stops
    // the pass before any contraction with other columns.
    if (!wired())
    {
        // design-phase skeleton: no bases wired, converge at once
        data_.add_residual(q_idx, irrep, 0.0);
        data_.set_converged(q_idx, irrep, true);
        return ResponseResult::success();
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
    const bool gamma = kq_orbits == nullptr && is_gamma_q(q_frac);
    const bool gamma_symm = gamma && ModuleSymmetry::Symmetry::symm_flag == 1;
    const bool gamma_orbit = gamma_symm && ucell_->symm.nrotk > 1;
    const bool orbit_mode = kq_orbits != nullptr || gamma_orbit;
    double worst = 0.0;
    if (orbit_mode)
    {
        const bool electric_field = false;
        const ResponseResult orbit = solve_response_orbit(q_idx, electric_field, kq_orbits);
        if (!orbit.ok)
        {
            return orbit;
        }
        worst = orbit.residual;
    }
    else
    {
        // Preserve the original nosym/non-Gamma solver and summation order.
        for (int iat = 0; iat < nat; ++iat)
        {
            for (int idir = 0; idir < 3; ++idir)
            {
                const ResponseResult column = solve_displacement(q_idx, iat, idir);
                if (!column.ok)
                {
                    return column;
                }
                worst = std::max(worst, column.residual);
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
                const int mode = 3 * iat + idir;
                xc_->compute_dvxc(*pw_rho_, a_r, dvxc_core[mode]);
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
    return {true, worst, {}};
}

DFPT_PW::ResponseResult DFPT_PW::Impl::run_q0_post(int q_idx)
{
    // Screened Born charges: the Gonze-Lee 2n+1 form consumes the
    // converged (screened) dpsi of every q = 0 displacement stashed by
    // solve_displacement, so it must run after the two-pass solves
    // above and before the LO-TO term below consumes it.
    if (q_idx != 0 || !data_.get_compute_q0() || !wired())
    {
        return ResponseResult::success();
    }
    if (!q0_.compute_born(gs_psi_, wg_, data_))
    {
        return ResponseResult::failure("Incomplete or nonfinite Born-charge response");
    }
    symmetrize_q0_tensors();
    return ResponseResult::success();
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

void DFPT_PW::Impl::run_assemble(int q_idx, const QResponsePlan *kq_orbits)
{
    phon_.assemble(q_idx, data_);
    const bool symmetrize_q = kq_orbits != nullptr && !kq_orbits->ops.empty();
    if (symmetrize_q)
    {
        ModuleBase::ComplexMatrix matrix = data_.get_dynmat(q_idx);
        reconstruct_q_matrix(kq_orbits->ops, matrix);
        data_.set_dynmat(q_idx, matrix);
        data_.set_dynmat_raw(q_idx, matrix);
    }
    const ModuleBase::Vector3<double> q_frac = data_.get_qvec(q_idx);
    const bool wired_gamma = wired() && is_gamma_q(q_frac);
    const bool gamma_symm = wired_gamma && ModuleSymmetry::Symmetry::symm_flag == 1;
    const bool complete_star = gamma_symm && ucell_->symm.nrotk > 1;
    const bool complete_tr = wired_gamma && gs_time_reversal_reduced_;
    if (complete_star || complete_tr)
    {
        // Complete the IBZ bilinears with the same mode action used by
        // the SCF projector, before ASR or LO-TO changes the physical
        // matrix. No arbitrary phases or degenerate-band rotations of
        // different k-point wavefunctions enter this contraction.
        std::vector<ModeOpImage> completion_ops = orbit_ops_;
        if (!complete_star)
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

DFPT_PW::ResponseResult DFPT_PW::Impl::run_prepared_q(int q_idx, const QResponsePlan *kq_orbits)
{
    // Explicit lists enter with both states prepared but no symmetry orbits.
    ResponseResult disp_status = ResponseResult::success();
    const int nirr = data_.get_nirr(q_idx);
    for (int irrep = 0; disp_status.ok && irrep < nirr; ++irrep)
    {
        data_.set_converged(q_idx, irrep, false);
        data_.set_current_iter(q_idx, irrep, 0);
        disp_status = run_displacement_irrep_pass(q_idx, irrep, kq_orbits);
        data_.set_current_iter(q_idx, irrep, 1);
    }
    if (disp_status.ok && wired())
    {
        disp_status = require_q_converged(q_idx);
    }
    if (!disp_status.ok)
    {
        return disp_status;
    }
    const ResponseResult polar_status = run_q0_post(q_idx);
    if (!polar_status.ok)
    {
        return polar_status;
    }
    run_assemble(q_idx, kq_orbits);
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::run_report()
{
    ModuleBase::TITLE("DFPT_PW", "run_report");
    ModuleBase::timer::Scope timer("DFPT_PW", "run_report");
    const int nq = pimpl_->qlist_.get_nq();
    for (int q_idx = 0; q_idx < nq; ++q_idx)
    {
        const ModuleBase::Vector3<double> q_frac = pimpl_->data_.get_qvec(q_idx);
        const bool use_finite_q = pimpl_->wired() && !is_gamma_q(q_frac);
        ResponseResult q_status = ResponseResult::success();
        if (use_finite_q && q_idx == 0 && pimpl_->data_.get_compute_q0())
        {
            q_status = ResponseResult::failure("Polar response requires Gamma as the first q point");
        }
        else if (use_finite_q)
        {
            q_status = pimpl_->run_non_gamma(q_idx);
        }
        else
        {
            q_status = pimpl_->run_q0_pre(q_idx);
            if (q_status.ok)
            {
                q_status = pimpl_->run_prepared_q(q_idx, nullptr);
            }
        }
        if (!q_status.ok)
        {
            pimpl_->phon_.clear_elec_dyn();
            pimpl_->data_.discard_responses();
            return q_status;
        }
    }
    return ResponseResult::success();
}

void DFPT_PW::run()
{
    const ResponseResult result = run_report();
    if (!result.ok)
    {
        ModuleBase::WARNING_QUIT("DFPT_PW", result.message);
    }
}

} // namespace ModuleDFPT
