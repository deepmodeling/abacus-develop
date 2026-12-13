#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::update_one_block(
    const HSOperator<T, Device> &op,
    T *psi,
    const std::vector<int> &cols,
    int l,
    int nblk,
    SmallSubspace &subspace)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "update_one_block");
    const int dim = nblk * l;
    const T *eigvec = subspace.k.data();

    subspace.psi_new.assign(ld_psi_ * l, T(0));
    subspace.spsi_new.assign(ld_psi_ * l, T(0));
    subspace.hpsi_new.assign(ld_psi_ * l, T(0));
    subspace.p_new.assign(ld_psi_ * l, T(0));
    subspace.sp_new.assign(ld_psi_ * l, T(0));
    subspace.hp_new.assign(ld_psi_ * l, T(0));

    // coeff_state: full Ritz-vector rows [psi, w, p] -> new iterate.
    // coeff_p:     the [w, p] rows (psi rows zero) -> new search direction.
    subspace.coeff_state.resize(dim * l);
    subspace.coeff_p.resize(dim * l);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (l * l > openmp_work_threshold)
#endif
    for (int j = 0; j < l; ++j)
    {
        for (int i = 0; i < l; ++i)
        {
            const T c_psi = eigvec[i + j * dim];
            const T c_w = eigvec[(l + i) + j * dim];
            subspace.coeff_state[i + j * dim] = c_psi;
            subspace.coeff_state[(l + i) + j * dim] = c_w;
            subspace.coeff_p[i + j * dim] = T(0);
            subspace.coeff_p[(l + i) + j * dim] = c_w;
            if (nblk >= 3)
            {
                const T c_p = eigvec[(2 * l + i) + j * dim];
                subspace.coeff_state[(2 * l + i) + j * dim] = c_p;
                subspace.coeff_p[(2 * l + i) + j * dim] = c_p;
            }
        }
    }

    std::function<void(const Workspace &, const Workspace &, const Workspace &, Workspace &)> fill_basis =
        [&](const Workspace &a, const Workspace &b, const Workspace &c, Workspace &basis)
    {
        const int count = ld_psi_ * l;
        basis.resize(ld_psi_ * dim);
        T *second = basis.data() + count;
        copy_values<T, Device>(a.data(), count, basis.data());
        copy_values<T, Device>(b.data(), count, second);
        if (nblk >= 3)
        {
            T *third = basis.data() + 2 * count;
            copy_values<T, Device>(c.data(), count, third);
        }
    };

    std::function<void(const Workspace &, const Workspace &, Workspace &)> combine =
        [&](const Workspace &basis, const Workspace &coeff, Workspace &out)
    {
        const T one = T(1);
        const T zero = T(0);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, l, dim, &one, basis.data(), ld_psi_, coeff.data(), dim, &zero, out.data(), ld_psi_);
    };

    fill_basis(subspace.psi_l, subspace.w_l, subspace.p_l, subspace.basis);
    fill_basis(subspace.spsi_l, subspace.sw_l, subspace.sp_l, subspace.sbasis);
    fill_basis(subspace.hpsi_l, subspace.hw_l, subspace.hp_l, subspace.hbasis);

    const int coefficient_count = dim * l;
    Workspace state_coeff = upload_values<T, Device>(subspace.coeff_state.data(), coefficient_count);
    Workspace direction_coeff = upload_values<T, Device>(subspace.coeff_p.data(), coefficient_count);

    combine(subspace.basis, state_coeff, subspace.psi_new);
    combine(subspace.sbasis, state_coeff, subspace.spsi_new);
    combine(subspace.hbasis, state_coeff, subspace.hpsi_new);
    combine(subspace.basis, direction_coeff, subspace.p_new);
    combine(subspace.sbasis, direction_coeff, subspace.sp_new);
    combine(subspace.hbasis, direction_coeff, subspace.hp_new);

    // A new direction combines W and P, whose nearly parallel contributions
    // can cancel before the next projection. Reusing the same coefficients for
    // HP/SP then amplifies their rounding error when the tiny P is normalized.
    const int direction_count = dim - l;
    std::vector<double> norms(dim, 0.0);
    const T *direction_basis = subspace.basis.data() + ld_psi_ * l;
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, direction_count, direction_basis, direction_basis, norms.data());
    double *new_norms = norms.data() + direction_count;
    PPCGVectorOps<T, Device>::column_products(
        n_dim_, ld_psi_, l, subspace.p_new.data(), subspace.p_new.data(), new_norms);
    reduce_pool_values(norms.data(), dim);
    std::vector<int> refresh;
    for (int column = 0; column < l; ++column)
    {
        double reference_norm = 0.0;
        for (int row = 0; row < direction_count; ++row)
        {
            reference_norm += norms[row] * std::norm(subspace.coeff_p[l + row + column * dim]);
        }
        if (new_norms[column] < 0.5 * reference_norm)
        {
            refresh.push_back(column);
        }
    }
    if (!refresh.empty())
    {
        Workspace directions;
        copy_cols(subspace.p_new.data(), refresh, directions);
        Workspace h_directions(directions.size(), T(0));
        Workspace s_directions(directions.size(), T(0));
        const int count = int(refresh.size());
        apply_h(op, directions.data(), h_directions.data(), count);
        apply_s(op, directions.data(), s_directions.data(), count);
        scatter_cols(subspace.hp_new.data(), refresh, h_directions);
        scatter_cols(subspace.sp_new.data(), refresh, s_directions);
    }

    scatter_cols(psi, cols, subspace.psi_new);
    scatter_cols(spsi_.data(), cols, subspace.spsi_new);
    scatter_cols(hpsi_.data(), cols, subspace.hpsi_new);
    scatter_cols(p_.data(), cols, subspace.p_new);
    scatter_cols(sp_.data(), cols, subspace.sp_new);
    scatter_cols(hp_.data(), cols, subspace.hp_new);
}

template <typename T, typename Device>
bool DiagoPPCG<T, Device>::rayleigh_ritz(
    T *psi,
    Real *eigenvalue,
    std::vector<int> &active_cols,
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

    if (sygvd_ok)
    {
        const int coefficient_count = n_band_ * n_band_;
        Workspace device_coeff = upload_values<T, Device>(rr_hsub_.data(), coefficient_count);
        const int sz = ld_psi_ * n_band_;
        copy_values<T, Device>(psi, sz, w_.data());
        copy_values<T, Device>(spsi_.data(), int(spsi_.size()), sw_.data());
        copy_values<T, Device>(hpsi_.data(), int(hpsi_.size()), hw_.data());

        zero_values<T, Device>(psi, sz);
        set_zero<T, Device>(spsi_);
        set_zero<T, Device>(hpsi_);

        const T one = T(1);
        const T zero = T(0);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, n_band_, &one, w_.data(), ld_psi_, device_coeff.data(), n_band_, &zero, psi,
            ld_psi_);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, n_band_, &one, sw_.data(), ld_psi_, device_coeff.data(), n_band_, &zero,
            spsi_.data(), ld_psi_);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, n_band_, &one, hw_.data(), ld_psi_, device_coeff.data(), n_band_, &zero,
            hpsi_.data(), ld_psi_);

        for (int j = 0; j < n_band_; ++j)
        {
            eigenvalue[j] = rr_eval_[j];
        }
        // Keep each conjugate direction attached to the same Ritz column
        // when the global solve mixes or permutes the retained states.
        const std::function<void(Workspace &)> rotate_direction = [&](Workspace &values)
        {
            copy_values<T, Device>(values.data(), int(values.size()), w_.data());
            set_zero<T, Device>(values);
            ModuleBase::gemm_op<T, Device>()(
                'N', 'N', n_dim_, n_band_, n_band_, &one, w_.data(), ld_psi_, device_coeff.data(), n_band_, &zero,
                values.data(), ld_psi_);
        };
        rotate_direction(p_);
        rotate_direction(sp_);
        rotate_direction(hp_);
    }
    else
    {
        // No rotation: just update eigenvalues with Rayleigh quotients.
        for (int j = 0; j < n_band_; ++j)
        {
            eigenvalue[j] = rr_eval_[j];
        }
    }

    compute_eigenpair_residual(eigenvalue);

    if (sygvd_ok)
    {
        lock_epairs(w_, ethr_band, active_cols);
    }
    else
    {
        // Without a successful global Rayleigh-Ritz solve, the columns are
        // not known to be ordered by eigenvalue.  Do not hard-lock an
        // arbitrary column based on its residual alone.
        active_cols.resize(n_band_);
        std::iota(active_cols.begin(), active_cols.end(), 0);
        max_residual_ =
            max_generalized_residual<T, Device>(hpsi_.data(), spsi_.data(), eigenvalue, ld_psi_, n_dim_, n_band_);
    }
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
    for (int j = 0; j < n_band_; ++j)
    {
        for (int i = j + 1; i < n_band_; ++i)
        {
            rr_ssub_[i + j * n_band_] = T(0);
        }
    }
    // X^H SX = R^H R. Right multiplication by the upper triangular R^{-1}
    // keeps a previously locked prefix independent of the active columns.
    const int coefficient_count = n_band_ * n_band_;
    Workspace device_coeff = upload_values<T, Device>(rr_ssub_.data(), coefficient_count);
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
    // The non-Ritz sweep changes the column basis too. Transform the
    // conjugate directions and both cached images with the same coefficients.
    rotate(p_.data());
    rotate(sp_.data());
    rotate(hp_.data());
    return true;
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::update_one_block(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi,
    const std::vector<int> &cols,
    int l,
    int nblk,
    SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::rayleigh_ritz(
    std::complex<float> *psi,
    float *eigenvalue,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::orthonormalize(std::complex<float> *psi);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::update_one_block(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi,
    const std::vector<int> &cols,
    int l,
    int nblk,
    SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::rayleigh_ritz(
    std::complex<double> *psi,
    double *eigenvalue,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::orthonormalize(std::complex<double> *psi);
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::update_one_block(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi,
    const std::vector<int> &cols,
    int l,
    int nblk,
    SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::rayleigh_ritz(
    std::complex<float> *psi,
    float *eigenvalue,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::orthonormalize(std::complex<float> *psi);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::update_one_block(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi,
    const std::vector<int> &cols,
    int l,
    int nblk,
    SmallSubspace &subspace);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::rayleigh_ritz(
    std::complex<double> *psi,
    double *eigenvalue,
    std::vector<int> &active_cols,
    const std::vector<double> &ethr_band);
template bool DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::orthonormalize(std::complex<double> *psi);
#endif

} // namespace hsolver
