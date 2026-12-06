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
    const Real *prec,
    std::ostream &log,
    const PPCGTraceContext &trace_context)
{
    const PPCGFunctionTimer timer("diag");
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
    std::vector<int> all_cols(ncol);
    std::iota(all_cols.begin(), all_cols.end(), 0);
    apply_h(op, psi_in, hpsi_.data(), ncol);
    apply_s(op, psi_in, spsi_.data(), ncol);
    double avg_iter = 1.0;
    int iter = 1;
    std::vector<int> active_cols;
    active_cols.reserve(ncol);
    std::ofstream residual_trace;
    std::streamoff trace_id = 0;
    const char *residual_trace_path = std::getenv("ABACUS_PPCG_RESIDUAL_TRACE");
    bool trace_writer = false;
    if (residual_trace_path != nullptr)
    {
        const auto world = ModuleBase::world_comm_domain();
        trace_writer = world.rank() == 0;
    }
    if (trace_writer)
    {
        // A single writer avoids file corruption when several MPI pools solve
        // different k-points concurrently.
        residual_trace.open(residual_trace_path, std::ios::out | std::ios::app | std::ios::ate);
        if (residual_trace.is_open())
        {
            trace_id = residual_trace.tellp();
        }
        if (residual_trace)
        {
#ifdef _WIN32
            char *full_path = ::_fullpath(nullptr, residual_trace_path, 0);
#else
            char *full_path = ::realpath(residual_trace_path, nullptr);
#endif
            if (full_path != nullptr)
            {
                const std::string trace_filename(full_path);
                std::free(full_path);
                log << "PPCG residual trace written: " << trace_filename << std::endl;
            }
            else
            {
                log << "WARNING: PPCG residual trace opened, but the full path could not be resolved: "
                    << residual_trace_path << std::endl;
            }
            residual_trace << std::setprecision(std::numeric_limits<Real>::max_digits10);
            // Preserve earlier k-points and SCF/ionic steps. The append offset
            // identifies this solve without a global counter or persistent state.
            if (trace_id == 0)
            {
                residual_trace << "iteration,stage,max_residual";
                for (int ib = 0; ib < ncol; ++ib)
                {
                    residual_trace << ",eigenvalue_" << ib;
                }
                residual_trace << ",local_overlap_min,local_overlap_max,local_overlap_condition"
                               << ",scf_iteration,kpoint,solve_id\n";
            }
        }
    }
    const bool write_residual_trace = residual_trace.is_open() && residual_trace.good();
    int residual_trace_writer_count = write_residual_trace ? 1 : 0;
    reduce_pool_values(&residual_trace_writer_count, 1);
    const bool residual_trace_enabled = residual_trace_writer_count > 0;
    Real local_overlap_min = std::numeric_limits<Real>::quiet_NaN();
    Real local_overlap_max = std::numeric_limits<Real>::quiet_NaN();
    Real local_overlap_condition = std::numeric_limits<Real>::quiet_NaN();
    auto record_residual = [&](int iteration, const char *stage)
    {
        if (!residual_trace_enabled)
        {
            return;
        }
        const Real max_residual =
            max_generalized_residual<T, Device>(hpsi_.data(), spsi_.data(), eigenvalue_in, ld_psi_, n_dim_, ncol);
        if (!write_residual_trace)
        {
            return;
        }
        residual_trace << iteration << ',' << stage << ',' << max_residual;
        for (int ib = 0; ib < ncol; ++ib)
        {
            residual_trace << ',' << eigenvalue_in[ib];
        }
        residual_trace << ',' << local_overlap_min << ',' << local_overlap_max << ',' << local_overlap_condition << ','
                       << trace_context.scf_iteration << ',' << trace_context.kpoint << ',' << trace_id << '\n';
    };
    auto measure_local_overlap = [&](const SmallSubspace &local_subspace, const int local_dim)
    {
        if (!write_residual_trace)
        {
            return;
        }
        std::vector<T> overlap = local_subspace.m;
        std::vector<Real> overlap_eigenvalues(local_dim);
        try
        {
            container::kernels::lapack_heevd<T, container::DEVICE_CPU>()(
                local_dim, overlap.data(), local_dim, overlap_eigenvalues.data());
        }
        catch (const std::exception &)
        {
            // Trace diagnostics must not change the solver's MPI control flow.
            local_overlap_min = std::numeric_limits<Real>::quiet_NaN();
            local_overlap_max = std::numeric_limits<Real>::quiet_NaN();
            local_overlap_condition = std::numeric_limits<Real>::infinity();
            return;
        }
        const Real min_eigenvalue = overlap_eigenvalues.front();
        const Real max_eigenvalue = overlap_eigenvalues.back();
        const Real minimum_overlap_magnitude = Real(1.0e-30);
        const Real denominator = std::max(std::abs(min_eigenvalue), minimum_overlap_magnitude);
        const Real condition = std::abs(max_eigenvalue) / denominator;
        if (std::isnan(local_overlap_condition) || condition > local_overlap_condition)
        {
            local_overlap_min = min_eigenvalue;
            local_overlap_max = max_eigenvalue;
            local_overlap_condition = condition;
        }
    };
    // Initialize with Rayleigh-Ritz.
    bool last_rr_succeeded = rayleigh_ritz(psi_in, eigenvalue_in, active_cols, ethr_band);
    const bool needs_startup_global_correction = !active_cols.empty() && sbsize_ < ncol;
    // The Ritz transformation updates X, HX and SX with identical coefficients.
    record_residual(0, "initial_rr");
    Workspace active_vector;
    Workspace s_active_vector;
    Workspace h_active_vector;
    std::vector<int> cols;
    cols.reserve(std::min(sbsize_, ncol));
    SmallSubspace subspace;
    bool use_p = false;                               // previous search direction becomes available after
                                                      // the first block update.
    Real best_res = std::numeric_limits<Real>::max(); // best residual seen
    int no_improve = 0;                               // iterations since the residual last decreased
    while (!active_cols.empty() && iter <= maxiter_)
    {
        OperatorBlock discarded;
        // Near the floating-point cancellation scale, form a reliable
        // residual before using it as a new search direction. This safeguard
        // also covers cancellation in the W/P recurrence, not only in the
        // explicit projection of P. The final fresh residual remains the
        // convergence certificate; this scale is not an error bound.
        Real spectral_scale = Real(1);
        for (int ib = 0; ib < ncol; ++ib)
        {
            spectral_scale = std::max(spectral_scale, std::abs(eigenvalue_in[ib]));
        }
        const Real reliable_update_threshold = std::sqrt(std::numeric_limits<Real>::epsilon()) * spectral_scale;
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
            reduce_pool_values(residual_norms.data(), ncol);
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
            bool accepted = refine_stalled_residual(op, psi_in, eigenvalue_in, ethr_band, all_cols, refinement_band);
            int refinement_attempts = 1;
            lock_epairs(w_, ethr_band, active_cols);
            if (final_refinement_window)
            {
                // Like a block update, one outer sweep can visit every retained
                // band. Spending an outer iteration on each neighbor can use
                // the entire remaining budget without returning to block work.
                for (int band = 0; band < ncol && !active_cols.empty(); ++band)
                {
                    const bool improved = refine_stalled_residual(op, psi_in, eigenvalue_in, ethr_band, all_cols, band);
                    accepted = accepted || improved;
                    ++refinement_attempts;
                    lock_epairs(w_, ethr_band, active_cols);
                }
            }
            record_residual(iter, "residual_refinement");
            set_zero<T, Device>(p_);
            set_zero<T, Device>(sp_);
            set_zero<T, Device>(hp_);
            use_p = false;
            avg_iter += double(refinement_attempts) / double(ncol);
            if (accepted || active_cols.empty())
            {
                ++iter;
                continue;
            }
            // An unsuccessful sweep must return to block iteration rather
            // than retrying identical corrections until the budget expires.
            no_improve = 0;
        }
        local_overlap_min = std::numeric_limits<Real>::quiet_NaN();
        local_overlap_max = std::numeric_limits<Real>::quiet_NaN();
        local_overlap_condition = std::numeric_limits<Real>::quiet_NaN();
        const int nact = int(active_cols.size());
        const int nsb = 1 + (nact - 1) / sbsize_;
        // Keep the same number of local blocks and the same size limit, but
        // distribute the remainder evenly.  When the limit permits it, this
        // avoids a trailing one-column block that cannot exchange search
        // directions with a neighboring degenerate Ritz vector.
        const int base_block_size = nact / nsb;
        const int larger_block_count = nact % nsb;
        // Precondition the residual.
        divide_by_preconditioner(active_cols, device_prec_.data(), w_);
        copy_cols(w_.data(), active_cols, active_vector);
        s_active_vector.assign(ld_psi_ * nact, T(0));
        apply_s(op, active_vector.data(), s_active_vector.data(), nact);
        scatter_cols(sw_.data(), active_cols, s_active_vector);
        project_against(psi_in, spsi_.data(), nullptr, all_cols, w_, sw_, nullptr, active_cols);
        // Apply H to the search direction.
        copy_cols(w_.data(), active_cols, active_vector);
        h_active_vector.assign(ld_psi_ * nact, T(0));
        copy_cols(sw_.data(), active_cols, s_active_vector);
        apply_h(op, active_vector.data(), h_active_vector.data(), nact);
        scatter_cols(hw_.data(), active_cols, h_active_vector);
        // Project the cached P, SP and HP together. Linearity preserves their
        // consistency without another Hamiltonian/overlap application except
        // when strong cancellation requires a fresh image of selected columns.
        if (use_p)
        {
            project_search_directions(op, psi_in, all_cols, active_cols);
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
            measure_local_overlap(subspace, local_dim);
            solve_small_generalized(local_dim, ncol, subspace);
            update_startup_global_subspace(psi_in, active_vector, s_active_vector, h_active_vector, nact, subspace);
        }
        else
        {
            const int nblk = use_p ? 3 : 2;
            int i0 = 0;
            for (int isb = 0; isb < nsb; ++isb)
            {
                int l = base_block_size;
                if (isb < larger_block_count)
                {
                    ++l;
                }
                cols.assign(active_cols.begin() + i0, active_cols.begin() + i0 + l);
                build_small_subspace(psi_in, cols, nblk, subspace);
                const int local_dim = nblk * l;
                measure_local_overlap(subspace, local_dim);
                const int valid_ritz_count = solve_small_generalized(local_dim, l, subspace);
                collect_discarded_ritz(subspace, l, valid_ritz_count, discarded);
                update_one_block(op, psi_in, cols, l, nblk, subspace);
                i0 += l;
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
            perform_rr = !orthonormalize(psi_in);
        }
        if (!perform_rr)
        {
            perform_rr = update_block_gradient(psi_in, eigenvalue_in, ethr_band);
        }
        last_rr_succeeded = false;
        if (perform_rr)
        {
            last_rr_succeeded = rayleigh_ritz(psi_in, eigenvalue_in, active_cols, ethr_band);
        }
        // A residual only certifies the retained eigenpairs, not that no lower
        // state was discarded by another local block. Inspect those available
        // directions before accepting a newly converged set of columns.
        if (!perform_rr || last_rr_succeeded)
        {
            const bool recovered =
                recover_competing_ritz(op, psi_in, eigenvalue_in, last_rr_succeeded, active_cols, ethr_band, discarded);
            if (recovered)
            {
                last_rr_succeeded = true;
                perform_rr = true;
                use_p = false;
            }
        }
        if (last_rr_succeeded && active_cols.empty())
        {
            // A small cached residual is only tentative. Refresh the
            // operator images before stopping, and keep iterating if
            // roundoff had made the cached criterion overly optimistic.
            apply_h(op, psi_in, hpsi_.data(), ncol);
            apply_s(op, psi_in, spsi_.data(), ncol);
            compute_eigenpair_residual(eigenvalue_in);
            lock_epairs(w_, ethr_band, active_cols);
            if (!active_cols.empty())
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
        const char *stage = perform_rr ? "rayleigh_ritz" : "block_sweep";
        record_residual(iter, stage);
        ++iter;
    }
    // Final consistency: ensure H|psi> and S|psi> match the returned vectors,
    // then classify convergence from those final residuals rather than from a
    // cached Rayleigh-Ritz state.
    apply_h(op, psi_in, hpsi_.data(), ncol);
    apply_s(op, psi_in, spsi_.data(), ncol);
    compute_eigenpair_residual(eigenvalue_in);
    if (last_rr_succeeded)
    {
        lock_epairs(w_, ethr_band, active_cols);
    }
    else
    {
        active_cols = all_cols;
        max_residual_ =
            max_generalized_residual<T, Device>(hpsi_.data(), spsi_.data(), eigenvalue_in, ld_psi_, n_dim_, ncol);
    }
    active_band_count_ = int(active_cols.size());
    if (!active_cols.empty())
    {
        first_active_band_ = active_cols.front();
        first_active_threshold_ = std::max(Real(ethr_band[first_active_band_]), diag_thr_);
    }
    converged_ = last_rr_succeeded && active_cols.empty();
    iteration_limit_reached_ = !converged_ && iter > maxiter_;
    if (!active_cols.empty())
    {
        const char *failure_stage = iteration_limit_reached_ ? "max_iterations" : "final_residual_failure";
        record_residual(iter - 1, failure_stage);
    }
    record_residual(iter - 1, "final");
    return avg_iter;
}
template class DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>;
template class DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>;
#ifdef __CUDA
template class DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>;
template class DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
