#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::update_one_block(
    const HSOperator<T, Device> &op,
    T *psi,
    const int first,
    const int count,
    const int nblk,
    const SmallSubspace &subspace)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "update_one_block");
    const int dim = nblk * count;
    const int direction_count = dim - count;
    const int offset = first * ld_psi_;
    const int block_size = count * ld_psi_;
    const int coefficient_count = dim * count;
    const Workspace coefficients = upload_values<T, Device>(subspace.k.data(), coefficient_count);
    const T *direction_coefficients = coefficients.data() + count;
    const T one = T(1);
    const T zero = T(0);

    // The basis owns the old columns. Write the updated states and directions
    // directly into their slots, using only the W and P rows for the latter.
    const std::function<void(const Workspace &, T *, T *)> combine =
        [&](const Workspace &basis, T *states, T *directions)
    {
        T *state = states + offset;
        T *direction = directions + offset;
        const T *direction_basis = basis.data() + block_size;
        zero_values<T, Device>(state, block_size);
        zero_values<T, Device>(direction, block_size);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, count, dim, &one, basis.data(), ld_psi_, coefficients.data(), dim, &zero, state, ld_psi_);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, count, direction_count, &one, direction_basis, ld_psi_, direction_coefficients, dim,
            &zero, direction, ld_psi_);
    };
    combine(subspace.basis, psi, p_.data());
    combine(subspace.sbasis, spsi_.data(), sp_.data());
    combine(subspace.hbasis, hpsi_.data(), hp_.data());

    // A new direction combines W and P, whose nearly parallel contributions
    // can cancel before the next projection. Reusing the same coefficients for
    // HP/SP then amplifies their rounding error when the tiny P is normalized.
    T *directions = p_.data() + offset;
    std::vector<double> norms(dim, 0.0);
    const T *direction_basis = subspace.basis.data() + block_size;
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, direction_count, direction_basis, direction_basis, norms.data());
    double *new_norms = norms.data() + direction_count;
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, count, directions, directions, new_norms);
    Parallel_Reduce::reduce_pool(norms.data(), dim);
    std::vector<int> refresh;
    for (int column = 0; column < count; ++column)
    {
        double reference_norm = 0.0;
        for (int row = 0; row < direction_count; ++row)
        {
            reference_norm += norms[row] * std::norm(subspace.k[count + row + column * dim]);
        }
        if (new_norms[column] < 0.5 * reference_norm)
        {
            const int band = first + column;
            refresh.push_back(band);
        }
    }
    if (!refresh.empty())
    {
        Workspace selected;
        copy_cols(p_.data(), refresh, selected);
        Workspace h_directions(selected.size(), T(0));
        Workspace s_directions(selected.size(), T(0));
        const int refresh_count = int(refresh.size());
        apply_h(op, selected.data(), h_directions.data(), refresh_count);
        apply_s(op, selected.data(), s_directions.data(), refresh_count);
        scatter_cols(hp_.data(), refresh, h_directions);
        scatter_cols(sp_.data(), refresh, s_directions);
    }
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::rayleigh_ritz(
    T *psi,
    Real *eigenvalue,
    int &first_active,
    const std::vector<double> &ethr_band)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "rayleigh_ritz");
    ++rayleigh_ritz_count_;
    gram(psi, hpsi_.data(), n_band_, n_band_, rr_hsub_, n_band_);
    gram(psi, spsi_.data(), n_band_, n_band_, rr_ssub_, n_band_);

    bool local_sygvd_ok = false;
    try
    {
        HermitianLapack<T>::sygvd(n_band_, rr_hsub_.data(), rr_ssub_.data(), rr_eval_.data());
        local_sygvd_ok = true;
    }
    catch (const std::runtime_error &)
    {
        // The collective result below selects one common fallback on all ranks.
    }
    const bool sygvd_ok = all_pool_operations_succeeded(local_sygvd_ok);
    if (!sygvd_ok)
    {
        // LAPACK may overwrite the projected matrices before failing.  Re-form
        // them on every rank so all ranks enter the same fallback path.
        const Real minimum_overlap = Real(1.0e-30);
        gram(psi, hpsi_.data(), n_band_, n_band_, rr_hsub_, n_band_);
        gram(psi, spsi_.data(), n_band_, n_band_, rr_ssub_, n_band_);
        for (int ii = 0; ii < n_band_; ++ii)
        {
            rr_eval_[ii] = Real(std::real(rr_hsub_[ii + ii * n_band_])) /
                           std::max(Real(std::real(rr_ssub_[ii + ii * n_band_])), minimum_overlap);
        }
    }
    else
    {
        rotate_basis(psi, rr_hsub_);
    }
    std::copy_n(rr_eval_.data(), n_band_, eigenvalue);
    compute_eigenpair_residual(eigenvalue);
    // Measure every residual, but a failed solve cannot certify the order of the states.
    const int prefix = converged_prefix(ethr_band);
    first_active = sygvd_ok ? prefix : 0;
    return sygvd_ok;
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::orthonormalize(T *psi)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "orthonormalize");
    gram(psi, spsi_.data(), n_band_, n_band_, rr_ssub_, n_band_);
    bool local_success = false;
    try
    {
        container::kernels::lapack_potrf<T, container::DEVICE_CPU>()('U', n_band_, rr_ssub_.data(), n_band_);
        container::kernels::lapack_trtri<T, container::DEVICE_CPU>()('U', 'N', n_band_, rr_ssub_.data(), n_band_);
        local_success = true;
    }
    catch (const std::runtime_error &)
    {
        // The caller performs a common Rayleigh-Ritz fallback on all ranks.
    }
    if (!all_pool_operations_succeeded(local_success))
    {
        return false;
    }
    container::kernels::set_matrix<T, container::DEVICE_CPU>()('L', rr_ssub_.data(), n_band_);
    // X^H SX = R^H R. Right multiplication by the upper triangular R^{-1}
    // keeps a previously locked prefix independent of the active columns.
    rotate_basis(psi, rr_ssub_);
    return true;
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::rotate_basis(T *psi, const std::vector<T> &coefficients)
{
    const int coefficient_count = n_band_ * n_band_;
    Workspace device_coeff = upload_values<T, Device>(coefficients.data(), coefficient_count);
    const int size = ld_psi_ * n_band_;
    const T one = T(1);
    const T zero = T(0);
    const std::function<void(T *)> rotate = [&](T *values)
    {
        copy_values<T, Device>(values, size, w_.data());
        zero_values<T, Device>(values, size);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, n_band_, &one, w_.data(), ld_psi_, device_coeff.data(), n_band_, &zero, values,
            ld_psi_);
    };
    rotate(psi);
    rotate(hpsi_.data());
    rotate(spsi_.data());
    // Keep the directions and their operator images in the same basis as the states.
    rotate(p_.data());
    rotate(sp_.data());
    rotate(hp_.data());
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::update_one_block(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi,
    const int first,
    const int count,
    const int nblk,
    const SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::rayleigh_ritz(
    std::complex<float> *psi,
    float *eigenvalue,
    int &first_active,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::orthonormalize(std::complex<float> *psi);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::update_one_block(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi,
    const int first,
    const int count,
    const int nblk,
    const SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::rayleigh_ritz(
    std::complex<double> *psi,
    double *eigenvalue,
    int &first_active,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::orthonormalize(std::complex<double> *psi);
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::update_one_block(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi,
    const int first,
    const int count,
    const int nblk,
    const SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::rayleigh_ritz(
    std::complex<float> *psi,
    float *eigenvalue,
    int &first_active,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::orthonormalize(std::complex<float> *psi);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::update_one_block(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi,
    const int first,
    const int count,
    const int nblk,
    const SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::rayleigh_ritz(
    std::complex<double> *psi,
    double *eigenvalue,
    int &first_active,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::orthonormalize(std::complex<double> *psi);
#endif

} // namespace hsolver
