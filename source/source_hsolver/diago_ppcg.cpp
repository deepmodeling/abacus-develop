#include "module_linalg/orthonormal.h"
#include "ppcg_internal.h"

namespace hsolver
{
template <typename T, typename Device>
double DiagoPPCG<T, Device>::diag(
    const HSOperator<T, Device> &op,
    int ld_psi,
    int nband,
    int dim,
    T *psi_in,
    Real *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const Real *prec)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "diag");
    ld_psi_ = ld_psi;
    n_band_ = nband;
    n_dim_ = dim;
    converged_ = false;
    active_band_count_ = 0;
    iteration_limit_reached_ = false;
    max_residual_ = Real(0);
    first_active_band_ = -1;
    first_active_threshold_ = Real(0);
    rayleigh_ritz_count_ = 0;
    root_recovery_count_ = 0;
    validate_input(psi_in, eigenvalue_in, ethr_band, prec);
    device_prec_ = upload_values<Real, Device>(prec, n_dim_);
    // Allocate working storage.
    const int ncol = n_band_;
    const int sz = ld_psi_ * ncol;
    hpsi_.assign(sz, T(0));
    spsi_.assign(sz, T(0));
    w_.assign(sz, T(0));
    sw_.assign(sz, T(0));
    hw_.assign(sz, T(0));
    p_.assign(sz, T(0));
    sp_.assign(sz, T(0));
    hp_.assign(sz, T(0));
    rr_hsub_.resize(ncol * ncol);
    rr_ssub_.resize(ncol * ncol);
    rr_eval_.resize(ncol);
    apply_h(op, psi_in, hpsi_.data(), ncol);
    apply_s(op, psi_in, spsi_.data(), ncol);
    double avg_iter = 1.0;
    int iter = 1;
    // The active bands form the suffix [first_active, ncol).
    int first_active = 0;
    // Initialize with Rayleigh-Ritz.
    bool last_rr_succeeded = rayleigh_ritz(psi_in, eigenvalue_in, first_active, ethr_band);
    // A failed initial solve can leave a rank-deficient basis. Rebuild it
    // jointly with all residuals before considering discarded directions.
    const bool needs_startup_global_correction = !last_rr_succeeded || sbsize_ < ncol;
    SmallSubspace subspace;
    bool use_p = false;                               // previous search direction becomes available after
                                                      // the first block update.
    Real best_res = std::numeric_limits<Real>::max(); // best residual seen
    int no_improve = 0;                               // iterations since the residual last decreased
    const Real roundoff_scale = std::sqrt(std::numeric_limits<Real>::epsilon());
    while (first_active < ncol && iter <= maxiter_)
    {
        OperatorBlock discarded;
        // Near the floating-point cancellation scale, form a reliable
        // residual before using it as a new search direction. This safeguard
        // also covers cancellation in the W/P recurrence, not only in the
        // explicit projection of P. Final acceptance checks both the fresh
        // residual and S-orthonormality independently of this scale.
        Real spectral_scale = Real(1);
        for (int ib = 0; ib < ncol; ++ib)
        {
            spectral_scale = std::max(spectral_scale, std::abs(eigenvalue_in[ib]));
        }
        const Real reliable_update_threshold = roundoff_scale * spectral_scale;
        const bool near_precision = max_residual_ <= reliable_update_threshold;
        if (near_precision)
        {
            apply_h(op, psi_in, hpsi_.data(), ncol);
            apply_s(op, psi_in, spsi_.data(), ncol);
            apply_h(op, p_.data(), hp_.data(), ncol);
            apply_s(op, p_.data(), sp_.data(), ncol);
            if (last_rr_succeeded)
            {
                compute_eigenpair_residual(eigenvalue_in);
            }
            else
            {
                update_block_gradient(psi_in, eigenvalue_in, ethr_band);
            }
        }
        // At stagnation within a few stopping tolerances, another global
        // Ritz rotation can perturb already accurate vectors. Try a single
        // normalized residual correction before resuming the block iteration.
        // Reserve a final window for refinement before another Ritz rotation
        // can perturb near-converged states.
        const bool startup_correction = iter == 1 && needs_startup_global_correction;
        const int refinement_stagnation = 5;
        // Leave room for refinement and subsequent block iterations within
        // the existing budget, even when stagnation is detected late.
        const int refinement_budget = ncol + refinement_stagnation;
        const bool final_refinement_window = maxiter_ - iter < refinement_budget;
        bool near_band_thresholds = false;
        if (!startup_correction && last_rr_succeeded && near_precision &&
            (no_improve >= refinement_stagnation || final_refinement_window))
        {
            // Use the same per-band thresholds as locking. An already acceptable
            // empty band must not prevent refinement of a tightly converged band.
            std::vector<double> residual_norms(ncol, 0.0);
            PPCGVectorOps<T, Device>::column_products(
                n_dim_, ld_psi_, ncol, w_.data(), w_.data(), residual_norms.data());
            Parallel_Reduce::reduce_pool(residual_norms.data(), ncol);
            near_band_thresholds = true;
            for (int band = 0; band < ncol; ++band)
            {
                const double threshold = 4.0 * std::max(double(diag_thr_), ethr_band[band]);
                if (!std::isfinite(residual_norms[band]) || residual_norms[band] > threshold * threshold)
                {
                    near_band_thresholds = false;
                    break;
                }
            }
        }
        if (near_band_thresholds)
        {
            // Cycle through the retained states: errors in an already locked
            // neighbor can limit the attainable residual of the remaining pair.
            const int refinement_band = final_refinement_window ? -1 : iter % ncol;
            bool accepted = refine_stalled_residual(op, psi_in, eigenvalue_in, ethr_band, refinement_band);
            int refinement_attempts = 1;
            first_active = converged_prefix(ethr_band);
            if (final_refinement_window)
            {
                // Like a block update, one outer sweep can visit every retained
                // band. Spending an outer iteration on each neighbor can use
                // the entire remaining budget without returning to block work.
                for (int band = 0; band < ncol && first_active < ncol; ++band)
                {
                    const bool improved = refine_stalled_residual(op, psi_in, eigenvalue_in, ethr_band, band);
                    accepted = accepted || improved;
                    ++refinement_attempts;
                    first_active = converged_prefix(ethr_band);
                }
            }
            set_zero<T, Device>(p_);
            set_zero<T, Device>(sp_);
            set_zero<T, Device>(hp_);
            use_p = false;
            avg_iter += double(refinement_attempts) / double(ncol);
            if (accepted || first_active == ncol)
            {
                ++iter;
                continue;
            }
            // An unsuccessful sweep must return to block iteration rather
            // than retrying identical corrections until the budget expires.
            no_improve = 0;
        }
        const int nact = ncol - first_active;
        const int nsb = 1 + (nact - 1) / sbsize_;
        // Keep the same number of local blocks and the same size limit, but
        // distribute the remainder evenly.  When the limit permits it, this
        // avoids a trailing one-column block that cannot exchange search
        // directions with a neighboring degenerate Ritz vector.
        const int base_block_size = nact / nsb;
        const int larger_block_count = nact % nsb;
        // The active suffix is contiguous, so the operators can use it in place.
        const int offset = first_active * ld_psi_;
        const int active_size = nact * ld_psi_;
        T *active_vector = w_.data() + offset;
        T *s_active_vector = sw_.data() + offset;
        T *h_active_vector = hw_.data() + offset;
        PPCGVectorOps<T, Device>::precondition(n_dim_, ld_psi_, nact, device_prec_.data(), active_vector);
        zero_values<T, Device>(s_active_vector, active_size);
        apply_s(op, active_vector, s_active_vector, nact);
        project_against(psi_in, active_vector, s_active_vector, nullptr, nact);
        zero_values<T, Device>(h_active_vector, active_size);
        apply_h(op, active_vector, h_active_vector, nact);
        // Project the cached P, SP and HP together. Linearity preserves their
        // consistency without another Hamiltonian/overlap application except
        // when strong cancellation requires a fresh image of selected columns.
        if (use_p)
        {
            project_search_directions(op, psi_in, first_active);
        }
        avg_iter += double(nact) / double(ncol);
        // LOBPCG-style block subspace.  On the first sweep only [psi, w] is
        // available; afterwards the previous search direction p is added as a
        // third block, which restores the conjugate-gradient acceleration.
        // The w/p blocks are normalized to unit S-norm before building the
        // Gram matrix (see build_small_subspace), keeping M well-conditioned.
        // The startup correction needs a global [X, W_active] comparison to
        // retain the requested lowest roots.  All current Ritz vectors remain
        // available, while a converged prefix contributes no correction
        // vectors and stays outside the active iteration count.
        if (startup_correction)
        {
            const int local_dim = ncol + nact;
            build_startup_global_subspace(psi_in, active_vector, s_active_vector, h_active_vector, nact, subspace);
            solve_small_generalized(local_dim, ncol, subspace);
            update_startup_global_subspace(psi_in, active_vector, s_active_vector, h_active_vector, nact, subspace);
        }
        else
        {
            const int nblk = use_p ? 3 : 2;
            // Locking removes a prefix, so every local block is a contiguous range.
            int first = first_active;
            for (int isb = 0; isb < nsb; ++isb)
            {
                int l = base_block_size;
                if (isb < larger_block_count)
                {
                    ++l;
                }
                build_small_subspace(psi_in, first, l, nblk, subspace);
                const int local_dim = nblk * l;
                const int valid_ritz_count = solve_small_generalized(local_dim, l, subspace);
                collect_discarded_ritz(subspace, l, valid_ritz_count, discarded);
                update_one_block(op, psi_in, first, l, nblk, subspace);
                first += l;
            }
        }
        use_p = true;
        // Refresh cached images independently of the full Ritz cadence, so
        // rr_step=1 does not add two full H/S applications on every sweep.
        // Intermediate sweeps maintain S-orthonormality without diagonalizing
        // the full projected Hamiltonian.
        const bool scheduled_rr = (iter % rr_step_) == 0;
        const int operator_refresh_interval = 16;
        const bool refresh_operators = (iter % operator_refresh_interval) == 0 && !near_precision;
        if (refresh_operators)
        {
            apply_h(op, psi_in, hpsi_.data(), ncol);
            apply_s(op, psi_in, spsi_.data(), ncol);
            apply_h(op, p_.data(), hp_.data(), ncol);
            apply_s(op, p_.data(), sp_.data(), ncol);
        }
        // The startup subspace can insert a newly discovered lower root into
        // an old locked prefix. Reclassify it before freezing any column.
        bool perform_rr = scheduled_rr || startup_correction || iter == maxiter_;
        if (!perform_rr)
        {
            gram(psi_in, spsi_.data(), ncol, ncol, rr_ssub_, ncol);
            perform_rr = !orthonormalize(psi_in, rr_ssub_);
        }
        if (!perform_rr)
        {
            perform_rr = update_block_gradient(psi_in, eigenvalue_in, ethr_band);
        }
        last_rr_succeeded = false;
        if (perform_rr)
        {
            last_rr_succeeded = rayleigh_ritz(psi_in, eigenvalue_in, first_active, ethr_band);
        }
        // A residual only certifies the retained eigenpairs, not that no lower
        // state was discarded by another local block. Inspect those available
        // directions before accepting a newly converged set of columns.
        if (!perform_rr || last_rr_succeeded)
        {
            const bool recovered = recover_competing_ritz(
                op, psi_in, eigenvalue_in, last_rr_succeeded, first_active, ethr_band, discarded);
            if (recovered)
            {
                last_rr_succeeded = true;
                perform_rr = true;
                use_p = false;
            }
        }
        if (last_rr_succeeded && first_active == ncol)
        {
            // A small cached residual is only tentative. Refresh the
            // operator images before stopping, and keep iterating if
            // roundoff had made the cached criterion overly optimistic.
            apply_h(op, psi_in, hpsi_.data(), ncol);
            apply_s(op, psi_in, spsi_.data(), ncol);
            compute_eigenpair_residual(eigenvalue_in);
            first_active = converged_prefix(ethr_band);
            if (first_active < ncol)
            {
                set_zero<T, Device>(p_);
                set_zero<T, Device>(sp_);
                set_zero<T, Device>(hp_);
                use_p = false;
            }
        }
        // Restart the search direction if the residual keeps rising.  With a
        // poor preconditioner the LOBPCG recurrence can stagnate (or slowly
        // diverge) instead of reducing the residual.  Requiring several
        // consecutive rises avoids resetting on a transient bump, and a reset
        // falls back to a steepest-descent step to recover the low eigenpairs.
        {
            const int stagnation_restart_interval = 15;
            const Real cur_res = max_residual_;
            if (cur_res < best_res)
            {
                best_res = cur_res;
                no_improve = 0;
            }
            else
            {
                ++no_improve;
            }
            if (no_improve >= stagnation_restart_interval)
            {
                set_zero<T, Device>(p_);
                set_zero<T, Device>(sp_);
                set_zero<T, Device>(hp_);
                use_p = false;
                no_improve = 0;
                best_res = cur_res;
            }
        }
        ++iter;
    }
    // A collapsed Ritz vector can have a tiny absolute residual for any
    // eigenvalue. Check the full overlap with fresh operator images. Allow
    // up to two corrections within the budget, rechecking both conditions.
    const int max_repairs = 2;
    double previous_error = std::numeric_limits<double>::infinity();
    for (int repairs = 0; repairs <= max_repairs; ++repairs)
    {
        apply_h(op, psi_in, hpsi_.data(), ncol);
        apply_s(op, psi_in, spsi_.data(), ncol);
        compute_eigenpair_residual(eigenvalue_in);
        const int prefix = converged_prefix(ethr_band);
        first_active = last_rr_succeeded ? prefix : 0;
        if (first_active < ncol)
        {
            break;
        }

        gram(psi_in, spsi_.data(), ncol, ncol, rr_ssub_, ncol);
        const double error = orth_error(rr_ssub_, ncol);
        if (error <= orth_tolerance<T>())
        {
            break;
        }
        first_active = 0;
        if (repairs == max_repairs || iter > maxiter_ || error >= previous_error)
        {
            break;
        }
        previous_error = error;
        // Correct small norm drift without perturbing the Ritz values.
        // Larger errors can indicate a collapsed vector and require a new solve.
        if (error > roundoff_scale || !orthonormalize(psi_in, rr_ssub_))
        {
            last_rr_succeeded = rayleigh_ritz(psi_in, eigenvalue_in, first_active, ethr_band);
        }
        avg_iter += 1.0;
        ++iter;
    }
    active_band_count_ = ncol - first_active;
    if (first_active < ncol)
    {
        first_active_band_ = first_active;
        first_active_threshold_ = std::max(Real(ethr_band[first_active]), diag_thr_);
    }
    converged_ = last_rr_succeeded && first_active == ncol;
    iteration_limit_reached_ = !converged_ && iter > maxiter_;
    return avg_iter;
}
template double DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::diag(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    int ld_psi,
    int nband,
    int dim,
    std::complex<float> *psi_in,
    float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const float *prec);
template double DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::diag(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    int ld_psi,
    int nband,
    int dim,
    std::complex<double> *psi_in,
    double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const double *prec);
#ifdef __CUDA
template double DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::diag(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    int ld_psi,
    int nband,
    int dim,
    std::complex<float> *psi_in,
    float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const float *prec);
template double DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::diag(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    int ld_psi,
    int nband,
    int dim,
    std::complex<double> *psi_in,
    double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const double *prec);
#endif

#ifdef __ROCM
// No PPCG ROCm kernels are provided. Keep CPU PPCG available in ROCm builds;
// reject a direct GPU call even when it bypasses INPUT validation.
template <>
double DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::diag(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &,
    int,
    int,
    int,
    std::complex<float> *,
    float *,
    const std::vector<double> &,
    const float *)
{
    throw std::invalid_argument("GPU PPCG requires a CUDA build.");
}

template <>
double DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::diag(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &,
    int,
    int,
    int,
    std::complex<double> *,
    double *,
    const std::vector<double> &,
    const double *)
{
    throw std::invalid_argument("GPU PPCG requires a CUDA build.");
}

#endif

} // namespace hsolver
