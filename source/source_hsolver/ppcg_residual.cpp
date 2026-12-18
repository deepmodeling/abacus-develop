#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
int DiagoPPCG<T, Device>::converged_prefix(const std::vector<double> &ethr_band)
{
    std::vector<double> nrm2_all(n_band_, 0.0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, n_band_, w_.data(), w_.data(), nrm2_all.data());
    Parallel_Reduce::reduce_pool(nrm2_all.data(), n_band_);
    int prefix = 0;
    max_residual_ = Real(0);
    for (int j = 0; j < n_band_; ++j)
    {
        const Real rnrm = std::sqrt(std::max(Real(nrm2_all[j]), Real(0)));
        if (!std::isfinite(rnrm))
        {
            max_residual_ = std::numeric_limits<Real>::infinity();
            continue;
        }
        max_residual_ = std::max(max_residual_, rnrm);
        const Real thr = std::max(Real(ethr_band[j]), diag_thr_);
        if (j == prefix && rnrm <= thr)
        {
            ++prefix;
        }
    }
    return prefix;
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::update_active_bands(
    const std::vector<double> &ethr_band, const bool ordered_ritz, std::vector<int> &active_cols)
{
    // Always measure the fresh residuals. Only an ordered Ritz basis can lock a prefix.
    const int prefix = converged_prefix(ethr_band);
    const int first = ordered_ritz ? prefix : 0;
    const int count = n_band_ - first;
    active_cols.resize(count);
    std::iota(active_cols.begin(), active_cols.end(), first);
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::refine_stalled_residual(
    const HSOperator<T, Device> &op,
    T *psi_in,
    Real *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const std::vector<int> &all_cols,
    const int band_hint)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "refine_stalled_residual");
    const int ncol = n_band_;
    const int sz = ld_psi_ * ncol;
    std::vector<double> old_norms(ncol, 0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, w_.data(), w_.data(), old_norms.data());
    Parallel_Reduce::reduce_pool(old_norms.data(), ncol);
    int selected = -1;
    double largest_relative_residual = 1.0;
    for (int band = 0; band < ncol; ++band)
    {
        const double threshold = std::max(double(diag_thr_), ethr_band[band]);
        const double relative_residual = old_norms[band] / (threshold * threshold);
        if (std::isfinite(relative_residual) && relative_residual > largest_relative_residual)
        {
            selected = band;
            largest_relative_residual = relative_residual;
        }
    }
    if (band_hint >= 0 && band_hint < ncol)
    {
        selected = band_hint;
    }
    if (selected < 0 || !std::isfinite(old_norms[selected]) || old_norms[selected] == 0.0)
    {
        return false;
    }
    const std::vector<int> selected_cols(1, selected);
    Workspace original;
    copy_cols(psi_in, selected_cols, original);
    const Real original_value = eigenvalue_in[selected];
    const Real value_magnitude = std::abs(original_value);
    const Real value_scale = std::max(Real(1), value_magnitude);
    const Real margin = Real(16) * std::numeric_limits<Real>::epsilon() * value_scale;
    const std::function<bool()> refine_value = [&]()
    {
        // An exact state can retain a few ulps of eigenvalue error. Its residual
        // is parallel to Sx, so projecting a vector correction would remove it.
        const int value_moment_count = 2 * ncol;
        std::vector<double> value_moments(value_moment_count, 0.0);
        double *value_overlap_norms = value_moments.data() + ncol;
        PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, w_.data(), spsi_.data(), value_moments.data());
        PPCGVectorOps<T, Device>::column_products(
            n_dim_, ld_psi_, ncol, spsi_.data(), spsi_.data(), value_overlap_norms);
        Parallel_Reduce::reduce_pool(value_moments.data(), value_moment_count);
        const double value_overlap_norm = value_overlap_norms[selected];
        if (value_overlap_norm > 0.0 && std::isfinite(value_overlap_norm))
        {
            const Real correction = Real(value_moments[selected] / value_overlap_norm);
            const Real candidate_value = original_value + correction;
            const bool above_previous = selected == 0 || candidate_value >= eigenvalue_in[selected - 1] - margin;
            const bool below_next = selected + 1 == ncol || candidate_value <= eigenvalue_in[selected + 1] + margin;
            if (std::isfinite(correction) && std::abs(correction) <= margin && candidate_value != original_value &&
                above_previous && below_next)
            {
                eigenvalue_in[selected] = candidate_value;
                compute_eigenpair_residual(eigenvalue_in);
                std::vector<double> value_residual_norms(ncol, 0.0);
                PPCGVectorOps<T, Device>::column_products(
                    n_dim_, ld_psi_, ncol, w_.data(), w_.data(), value_residual_norms.data());
                Parallel_Reduce::reduce_pool(value_residual_norms.data(), ncol);
                if (std::isfinite(value_residual_norms[selected]) &&
                    value_residual_norms[selected] < old_norms[selected])
                {
                    return true;
                }
                eigenvalue_in[selected] = original_value;
                compute_eigenpair_residual(eigenvalue_in);
            }
        }
        return false;
    };
    Workspace direction(sz, T(0));
    copy_values<T, Device>(w_.data(), sz, direction.data());
    divide_by_preconditioner(all_cols, device_prec_.data(), direction);
    Workspace h_direction(sz, T(0));
    Workspace s_direction(sz, T(0));
    Workspace response(sz, T(0));
    apply_s(op, direction.data(), s_direction.data(), ncol);
    project_against(psi_in, spsi_.data(), nullptr, all_cols, direction, s_direction, nullptr, all_cols);
    apply_h(op, direction.data(), h_direction.data(), ncol);
    typename PPCGWorkspaceType<Real, Device>::type device_values = upload_values<Real, Device>(eigenvalue_in, ncol);
    PPCGVectorOps<T, Device>::residual(
        n_dim_, ld_psi_, ncol, h_direction.data(), s_direction.data(), device_values.data(), response.data());
    const int moment_count = 5 * ncol;
    std::vector<double> moments(moment_count, 0.0);
    double *response_norms = moments.data() + ncol;
    double *residual_overlaps = moments.data() + 2 * ncol;
    double *response_overlaps = moments.data() + 3 * ncol;
    double *overlap_norms = moments.data() + 4 * ncol;
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, w_.data(), response.data(), moments.data());
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, response.data(), response.data(), response_norms);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, w_.data(), spsi_.data(), residual_overlaps);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, response.data(), spsi_.data(), response_overlaps);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, spsi_.data(), spsi_.data(), overlap_norms);
    Parallel_Reduce::reduce_pool(moments.data(), moment_count);
    std::vector<double> steps(ncol, 0);
    const double ss = overlap_norms[selected];
    const double vs = response_overlaps[selected];
    const double rs = residual_overlaps[selected];
    if (!(ss > 0.0) || !std::isfinite(ss))
    {
        return refine_value();
    }
    // Eliminate the eigenvalue correction from
    // min ||r + step * (H - lambda S) d - delta_lambda * Sx||^2.
    const double denominator = response_norms[selected] - vs * vs / ss;
    if (!(denominator > 0.0) || !std::isfinite(denominator))
    {
        return refine_value();
    }
    steps[selected] = -(moments[selected] - rs * vs / ss) / denominator;
    if (!std::isfinite(steps[selected]))
    {
        return refine_value();
    }
    typename PPCGWorkspaceType<double, Device>::type device_steps = upload_values<double, Device>(steps.data(), ncol);
    PPCGVectorOps<T, Device>::scale_columns(
        n_dim_, ld_psi_, ncol, device_steps.data(), direction.data(), s_direction.data(), h_direction.data());
    const T one(1);
    const int selected_offset = selected * ld_psi_;
    const T *selected_direction = direction.data() + selected_offset;
    T *selected_state = psi_in + selected_offset;
    ModuleBase::axpy_op<T, Device>()(ld_psi_, &one, selected_direction, 1, selected_state, 1);
    apply_h(op, psi_in, hpsi_.data(), ncol);
    apply_s(op, psi_in, spsi_.data(), ncol);
    const int normalization_count = 4 * ncol;
    std::vector<double> normalization(normalization_count, 0.0);
    double *state_norms = normalization.data() + ncol;
    double *candidate_residual_overlaps = normalization.data() + 2 * ncol;
    double *candidate_overlap_norms = normalization.data() + 3 * ncol;
    // Evaluate the Rayleigh correction from the small residual instead of
    // subtracting nearly equal Rayleigh quotients after division.
    PPCGVectorOps<T, Device>::residual(
        n_dim_, ld_psi_, ncol, hpsi_.data(), spsi_.data(), device_values.data(), response.data());
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, psi_in, response.data(), normalization.data());
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, psi_in, spsi_.data(), state_norms);
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, ncol, spsi_.data(), response.data(), candidate_residual_overlaps);
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, ncol, spsi_.data(), spsi_.data(), candidate_overlap_norms);
    Parallel_Reduce::reduce_pool(normalization.data(), normalization_count);
    std::vector<double> scales(ncol, 1);
    const double snorm = state_norms[selected];
    const double overlap_image_norm = candidate_overlap_norms[selected];
    Real candidate_energy = std::numeric_limits<Real>::quiet_NaN();
    if (snorm > 0 && overlap_image_norm > 0)
    {
        scales[selected] = 1 / std::sqrt(snorm);
        candidate_energy = original_value + Real(normalization[selected] / snorm);
        // Minimize the unscaled generalized residual for the candidate vector.
        // Keep its Rayleigh energy separately for the variational safeguard.
        eigenvalue_in[selected] = original_value + Real(candidate_residual_overlaps[selected] / overlap_image_norm);
    }
    typename PPCGWorkspaceType<double, Device>::type device_scales = upload_values<double, Device>(scales.data(), ncol);
    PPCGVectorOps<T, Device>::scale_columns(
        n_dim_, ld_psi_, ncol, device_scales.data(), psi_in, spsi_.data(), hpsi_.data());
    apply_h(op, psi_in, hpsi_.data(), ncol);
    apply_s(op, psi_in, spsi_.data(), ncol);
    compute_eigenpair_residual(eigenvalue_in);
    std::vector<double> new_norms(ncol, 0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncol, w_.data(), w_.data(), new_norms.data());
    Parallel_Reduce::reduce_pool(new_norms.data(), ncol);
    bool ordered = true;
    if (selected > 0)
    {
        ordered = eigenvalue_in[selected] >= eigenvalue_in[selected - 1] - margin;
    }
    if (selected + 1 < ncol)
    {
        ordered = ordered && eigenvalue_in[selected] <= eigenvalue_in[selected + 1] + margin;
    }
    const bool accepted = ordered && snorm > 0.0 && std::isfinite(snorm) && std::isfinite(new_norms[selected]) &&
                          new_norms[selected] < old_norms[selected] &&
                          eigenvalue_in[selected] <= original_value + margin &&
                          candidate_energy <= original_value + margin;
    if (!accepted)
    {
        scatter_cols(psi_in, selected_cols, original);
        eigenvalue_in[selected] = original_value;
        apply_h(op, psi_in, hpsi_.data(), ncol);
        apply_s(op, psi_in, spsi_.data(), ncol);
        compute_eigenpair_residual(eigenvalue_in);
        return refine_value();
    }
    return accepted;
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::compute_eigenpair_residual(const Real *eigenvalue)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "compute_eigenpair_residual");
    set_zero<T, Device>(w_);
    typename PPCGWorkspaceType<Real, Device>::type values = upload_values<Real, Device>(eigenvalue, n_band_);
    PPCGVectorOps<T, Device>::residual(n_dim_, ld_psi_, n_band_, hpsi_.data(), spsi_.data(), values.data(), w_.data());
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::update_block_gradient(const T *psi, Real *eigenvalue, const std::vector<double> &ethr_band)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "update_block_gradient");
    gram(psi, hpsi_.data(), n_band_, n_band_, rr_hsub_, n_band_);
    hermitize_projected(rr_hsub_, n_band_);
    for (int j = 0; j < n_band_; ++j)
    {
        // These are Rayleigh quotients for tracing, not ordered Ritz values.
        eigenvalue[j] = std::real(rr_hsub_[j + j * n_band_]);
    }
    copy_values<T, Device>(hpsi_.data(), int(hpsi_.size()), w_.data());
    const int coefficient_count = n_band_ * n_band_;
    Workspace device_coeff = upload_values<T, Device>(rr_hsub_.data(), coefficient_count);
    const T minus_one = T(-1);
    const T one = T(1);
    ModuleBase::gemm_op<T, Device>()(
        'N', 'N', n_dim_, n_band_, n_band_, &minus_one, spsi_.data(), ld_psi_, device_coeff.data(), n_band_, &one,
        w_.data(), ld_psi_);
    // Check the gradient without changing the locked prefix between Ritz solves.
    return converged_prefix(ethr_band) == n_band_;
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::update_active_bands(
    const std::vector<double> &ethr_band, const bool ordered_ritz, std::vector<int> &active_cols);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::refine_stalled_residual(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi_in,
    float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const std::vector<int> &all_cols,
    const int band_hint);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::compute_eigenpair_residual(
    const float *eigenvalue);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::update_block_gradient(
    const std::complex<float> *psi, float *eigenvalue, const std::vector<double> &ethr_band);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::update_active_bands(
    const std::vector<double> &ethr_band, const bool ordered_ritz, std::vector<int> &active_cols);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::refine_stalled_residual(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi_in,
    double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const std::vector<int> &all_cols,
    const int band_hint);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::compute_eigenpair_residual(
    const double *eigenvalue);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::update_block_gradient(
    const std::complex<double> *psi, double *eigenvalue, const std::vector<double> &ethr_band);
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::update_active_bands(
    const std::vector<double> &ethr_band, const bool ordered_ritz, std::vector<int> &active_cols);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::refine_stalled_residual(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi_in,
    float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const std::vector<int> &all_cols,
    const int band_hint);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::compute_eigenpair_residual(
    const float *eigenvalue);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::update_block_gradient(
    const std::complex<float> *psi, float *eigenvalue, const std::vector<double> &ethr_band);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::update_active_bands(
    const std::vector<double> &ethr_band, const bool ordered_ritz, std::vector<int> &active_cols);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::refine_stalled_residual(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi_in,
    double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const std::vector<int> &all_cols,
    const int band_hint);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::compute_eigenpair_residual(
    const double *eigenvalue);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::update_block_gradient(
    const std::complex<double> *psi, double *eigenvalue, const std::vector<double> &ethr_band);
#endif

} // namespace hsolver
