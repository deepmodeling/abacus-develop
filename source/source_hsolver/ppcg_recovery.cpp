#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::collect_discarded_ritz(
    const SmallSubspace &subspace,
    const int kept_count,
    const int valid_count,
    OperatorBlock &candidates) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "collect_discarded_ritz");
    const int count = valid_count - kept_count;
    if (count <= 0)
    {
        return;
    }
    const int dim = int(subspace.eval.size());
    const int offset = int(candidates.vectors.size());
    const T *host_coefficients = subspace.k.data() + kept_count * dim;
    const int coefficient_count = dim * count;
    Workspace device_coeff = upload_values<T, Device>(host_coefficients, coefficient_count);
    const T *coefficients = device_coeff.data();
    const T one(1);
    const T zero(0);
    const std::function<void(const Workspace &, Workspace &)> append = [&](const Workspace &basis, Workspace &output)
    {
        output.resize(offset + ld_psi_ * count, T(0));
        T *destination = output.data() + offset;
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, count, dim, &one, basis.data(), ld_psi_, coefficients, dim, &zero, destination, ld_psi_);
    };
    append(subspace.basis, candidates.vectors);
    append(subspace.hbasis, candidates.hvectors);
    append(subspace.sbasis, candidates.svectors);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::project_candidate_complement(
    const HSOperator<T, Device> &op, const T *psi, OperatorBlock &candidates) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "project_candidate_complement");
    const int count = int(candidates.vectors.size()) / ld_psi_;
    std::vector<int> basis_cols(n_band_);
    std::iota(basis_cols.begin(), basis_cols.end(), 0);
    std::vector<int> candidate_cols(count);
    std::iota(candidate_cols.begin(), candidate_cols.end(), 0);
    std::vector<double> norms(2 * count, 0.0);
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, count, candidates.vectors.data(), candidates.vectors.data(), norms.data());
    // Two passes suppress overlap left by cancellation against the retained X.
    for (int pass = 0; pass < 2; ++pass)
    {
        project_against(
            psi, spsi_.data(), hpsi_.data(), basis_cols, candidates.vectors, candidates.svectors, &candidates.hvectors,
            candidate_cols);
    }
    double *projected_norms = norms.data() + count;
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, count, candidates.vectors.data(), candidates.vectors.data(), projected_norms);
    const int norm_count = int(norms.size());
    Parallel_Reduce::reduce_pool(norms.data(), norm_count);
    const Real precision_floor = Real(10) * std::numeric_limits<Real>::epsilon();
    const Real minimum_retained_norm_ratio = Real(1.0e-8);
    const Real rank_threshold = std::max(minimum_retained_norm_ratio, precision_floor);
    std::vector<int> retained;
    std::vector<int> refresh;
    for (int column = 0; column < count; ++column)
    {
        const double before = norms[column];
        const double after = norms[count + column];
        if (!std::isfinite(before) || !std::isfinite(after) || after <= rank_threshold * before)
        {
            continue;
        }
        retained.push_back(column);
        if (after < 0.5 * before)
        {
            refresh.push_back(column);
        }
    }
    // Bound each operator batch by the number of target bands.
    for (int first = 0; first < int(refresh.size()); first += n_band_)
    {
        const int last = std::min(first + n_band_, int(refresh.size()));
        const std::vector<int> columns(refresh.begin() + first, refresh.begin() + last);
        Workspace vectors;
        copy_cols(candidates.vectors.data(), columns, vectors);
        Workspace hvectors(vectors.size(), T(0));
        Workspace svectors(vectors.size(), T(0));
        const int batch_count = int(columns.size());
        apply_h(op, vectors.data(), hvectors.data(), batch_count);
        apply_s(op, vectors.data(), svectors.data(), batch_count);
        scatter_cols(candidates.hvectors.data(), columns, hvectors);
        scatter_cols(candidates.svectors.data(), columns, svectors);
    }
    OperatorBlock projected;
    copy_cols(candidates.vectors.data(), retained, projected.vectors);
    copy_cols(candidates.hvectors.data(), retained, projected.hvectors);
    copy_cols(candidates.svectors.data(), retained, projected.svectors);
    candidates = std::move(projected);
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::recover_competing_ritz(
    const HSOperator<T, Device> &op,
    T *psi,
    Real *eigenvalue,
    const bool ordered_ritz,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band,
    OperatorBlock &candidates)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "recover_competing_ritz");
    if (candidates.vectors.empty())
    {
        return false;
    }
    Real upper_bound = eigenvalue[n_band_ - 1];
    if (!ordered_ritz)
    {
        // Between Ritz steps a column Rayleigh quotient is not an upper bound
        // on the largest target Ritz value. Use the Hermitian row-sum bound.
        upper_bound = std::numeric_limits<Real>::lowest();
        for (int row = 0; row < n_band_; ++row)
        {
            Real row_bound = std::real(rr_hsub_[row + row * n_band_]);
            for (int column = 0; column < n_band_; ++column)
            {
                if (column != row)
                {
                    row_bound += std::abs(rr_hsub_[row + column * n_band_]);
                }
            }
            upper_bound = std::max(upper_bound, row_bound);
        }
    }
    project_candidate_complement(op, psi, candidates);
    const int count = int(candidates.vectors.size()) / ld_psi_;
    if (count == 0)
    {
        return false;
    }
    std::vector<double> moments(2 * count, 0.0);
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, count, candidates.vectors.data(), candidates.svectors.data(), moments.data());
    double *energies = moments.data() + count;
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, count, candidates.vectors.data(), candidates.hvectors.data(), energies);
    const int moment_count = int(moments.size());
    Parallel_Reduce::reduce_pool(moments.data(), moment_count);
    const Real scale = std::max(Real(1), std::abs(upper_bound));
    const Real margin = Real(32) * std::numeric_limits<Real>::epsilon() * scale;
    std::vector<int> competing;
    for (int column = 0; column < count; ++column)
    {
        const double norm = moments[column];
        const double energy = moments[count + column];
        if (!std::isfinite(norm) || !std::isfinite(energy) || norm <= 0.0)
        {
            continue;
        }
        // Use the physical quotient, not an eigenvalue of the shifted-M
        // fallback; they need not represent the same projected problem.
        if (energy / norm < upper_bound - margin)
        {
            competing.push_back(column);
        }
    }
    if (competing.empty())
    {
        return false;
    }
    OperatorBlock selected;
    copy_cols(candidates.vectors.data(), competing, selected.vectors);
    copy_cols(candidates.hvectors.data(), competing, selected.hvectors);
    copy_cols(candidates.svectors.data(), competing, selected.svectors);
    // The selected copies own the surviving directions; release the larger
    // candidate buffers before constructing their orthogonal basis.
    candidates = OperatorBlock{};
    const int selected_count = int(competing.size());
    scale_to_unit_snorm(selected.vectors.data(), selected.svectors.data(), selected.hvectors.data(), selected_count);
    std::vector<T> overlap;
    gram(selected.vectors.data(), selected.svectors.data(), selected_count, selected_count, overlap, selected_count);
    hermitize_projected(overlap, selected_count);
    std::vector<Real> norms(selected_count);
    bool local_success = false;
    try
    {
        container::kernels::lapack_heevd<T, container::DEVICE_CPU>()(
            selected_count, overlap.data(), selected_count, norms.data());
        local_success = true;
    }
    catch (const std::runtime_error &)
    {
    }
    if (!all_pool_operations_succeeded(local_success))
    {
        throw std::runtime_error("PPCG: competing-direction overlap diagonalization failed.");
    }
    const Real precision_floor = Real(10) * std::numeric_limits<Real>::epsilon();
    const Real minimum_relative_overlap = Real(1.0e-8);
    const Real rank_threshold = std::max(minimum_relative_overlap, precision_floor);
    const Real cutoff = norms.back() * rank_threshold;
    int retained_count = 0;
    for (int column = 0; column < selected_count; ++column)
    {
        if (norms[column] <= cutoff)
        {
            continue;
        }
        const Real inverse_norm = Real(1) / std::sqrt(norms[column]);
        for (int row = 0; row < selected_count; ++row)
        {
            overlap[row + retained_count * selected_count] = overlap[row + column * selected_count] * inverse_norm;
        }
        ++retained_count;
    }
    if (retained_count == 0)
    {
        throw std::runtime_error("PPCG: competing-direction complement has zero numerical rank.");
    }
    const int coefficient_count = selected_count * retained_count;
    Workspace device_coeff = upload_values<T, Device>(overlap.data(), coefficient_count);
    OperatorBlock orthogonal;
    const T one(1);
    const T zero(0);
    const std::function<void(const Workspace &, Workspace &)> transform = [&](const Workspace &input, Workspace &output)
    {
        output.assign(ld_psi_ * retained_count, T(0));
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, retained_count, selected_count, &one, input.data(), ld_psi_, device_coeff.data(),
            selected_count, &zero, output.data(), ld_psi_);
    };
    transform(selected.vectors, orthogonal.vectors);
    transform(selected.hvectors, orthogonal.hvectors);
    transform(selected.svectors, orthogonal.svectors);
    selected = OperatorBlock{};
    SmallSubspace expanded;
    build_startup_global_subspace(
        psi, orthogonal.vectors, orthogonal.svectors, orthogonal.hvectors, retained_count, expanded);
    const int expanded_dim = n_band_ + retained_count;
    local_success = false;
    try
    {
        // No rank truncation of [X,Q]: X is retained intact and Q has already
        // been rank-revealed independently in its S-orthogonal complement.
        HermitianLapack<T>::sygvd(expanded_dim, expanded.k.data(), expanded.m.data(), expanded.eval.data());
        local_success = true;
    }
    catch (const std::runtime_error &)
    {
    }
    if (!all_pool_operations_succeeded(local_success))
    {
        throw std::runtime_error("PPCG: competing-direction Rayleigh-Ritz solve failed.");
    }
    update_startup_global_subspace(
        psi, orthogonal.vectors, orthogonal.svectors, orthogonal.hvectors, retained_count, expanded);
    std::copy_n(expanded.eval.data(), n_band_, eigenvalue);
    set_zero<T, Device>(p_);
    set_zero<T, Device>(sp_);
    set_zero<T, Device>(hp_);
    compute_eigenpair_residual(eigenvalue);
    update_active_bands(ethr_band, true, active_cols);
    ++rayleigh_ritz_count_;
    ++root_recovery_count_;
    return true;
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::collect_discarded_ritz(
    const SmallSubspace &subspace,
    const int kept_count,
    const int valid_count,
    OperatorBlock &candidates) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::project_candidate_complement(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op, const std::complex<float> *psi,
    OperatorBlock &candidates) const;
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::recover_competing_ritz(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi,
    float *eigenvalue,
    const bool ordered_ritz,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band,
    OperatorBlock &candidates);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::collect_discarded_ritz(
    const SmallSubspace &subspace,
    const int kept_count,
    const int valid_count,
    OperatorBlock &candidates) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::project_candidate_complement(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op, const std::complex<double> *psi,
    OperatorBlock &candidates) const;
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::recover_competing_ritz(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi,
    double *eigenvalue,
    const bool ordered_ritz,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band,
    OperatorBlock &candidates);
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::collect_discarded_ritz(
    const SmallSubspace &subspace,
    const int kept_count,
    const int valid_count,
    OperatorBlock &candidates) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::project_candidate_complement(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op, const std::complex<float> *psi,
    OperatorBlock &candidates) const;
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::recover_competing_ritz(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi,
    float *eigenvalue,
    const bool ordered_ritz,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band,
    OperatorBlock &candidates);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::collect_discarded_ritz(
    const SmallSubspace &subspace,
    const int kept_count,
    const int valid_count,
    OperatorBlock &candidates) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::project_candidate_complement(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op, const std::complex<double> *psi,
    OperatorBlock &candidates) const;
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::recover_competing_ritz(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi,
    double *eigenvalue,
    const bool ordered_ritz,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band,
    OperatorBlock &candidates);
#endif

} // namespace hsolver
