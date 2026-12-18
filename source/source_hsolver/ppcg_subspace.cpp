#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::build_startup_global_subspace(
    const T *psi,
    Workspace &w_active,
    Workspace &sw_active,
    Workspace &hw_active,
    const int active_count,
    SmallSubspace &subspace)
{
    scale_to_unit_snorm(w_active.data(), sw_active.data(), hw_active.data(), active_count);

    const int state_count = n_band_;
    const int correction_offset = state_count;
    const int local_dim = state_count + active_count;
    const int matrix_size = local_dim * local_dim;
    subspace.k.assign(matrix_size, T(0));
    subspace.m.assign(matrix_size, T(0));
    subspace.eval.resize(local_dim);
    std::vector<T> gram_workspace;

    insert_startup_gram_block(psi, hpsi_.data(), state_count, state_count, 0, 0, local_dim, subspace.k, gram_workspace);
    insert_startup_gram_block(
        psi, hw_active.data(), state_count, active_count, 0, correction_offset, local_dim, subspace.k, gram_workspace);
    insert_startup_gram_block(
        w_active.data(), hpsi_.data(), active_count, state_count, correction_offset, 0, local_dim, subspace.k,
        gram_workspace);
    insert_startup_gram_block(
        w_active.data(), hw_active.data(), active_count, active_count, correction_offset, correction_offset, local_dim,
        subspace.k, gram_workspace);
    insert_startup_gram_block(psi, spsi_.data(), state_count, state_count, 0, 0, local_dim, subspace.m, gram_workspace);
    insert_startup_gram_block(
        psi, sw_active.data(), state_count, active_count, 0, correction_offset, local_dim, subspace.m, gram_workspace);
    insert_startup_gram_block(
        w_active.data(), spsi_.data(), active_count, state_count, correction_offset, 0, local_dim, subspace.m,
        gram_workspace);
    insert_startup_gram_block(
        w_active.data(), sw_active.data(), active_count, active_count, correction_offset, correction_offset, local_dim,
        subspace.m, gram_workspace);

    hermitize_projected(subspace.k, local_dim);
    hermitize_projected(subspace.m, local_dim);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::update_startup_global_subspace(
    T *psi,
    const Workspace &w_active,
    const Workspace &sw_active,
    const Workspace &hw_active,
    const int active_count,
    const SmallSubspace &subspace)
{
    const int local_dim = n_band_ + active_count;
    const int coefficient_count = local_dim * n_band_;
    Workspace device_coeff = upload_values<T, Device>(subspace.k.data(), coefficient_count);
    const T *state_coefficients = device_coeff.data();
    const T *correction_coefficients = state_coefficients + n_band_;
    const T one = T(1);
    const T zero = T(0);

    set_zero<T, Device>(w_);
    set_zero<T, Device>(sw_);
    set_zero<T, Device>(hw_);
    set_zero<T, Device>(p_);
    set_zero<T, Device>(sp_);
    set_zero<T, Device>(hp_);

    std::function<void(const T *, const T *, T *)> combine_state = [&](const T *state, const T *correction, T *output)
    {
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, n_band_, &one, state, ld_psi_, state_coefficients, local_dim, &zero, output,
            ld_psi_);
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, active_count, &one, correction, ld_psi_, correction_coefficients, local_dim,
            &one, output, ld_psi_);
    };
    std::function<void(const T *, T *)> combine_direction = [&](const T *correction, T *output)
    {
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, n_band_, active_count, &one, correction, ld_psi_, correction_coefficients, local_dim,
            &zero, output, ld_psi_);
    };

    combine_state(psi, w_active.data(), w_.data());
    combine_state(spsi_.data(), sw_active.data(), sw_.data());
    combine_state(hpsi_.data(), hw_active.data(), hw_.data());
    combine_direction(w_active.data(), p_.data());
    combine_direction(sw_active.data(), sp_.data());
    combine_direction(hw_active.data(), hp_.data());

    copy_values<T, Device>(w_.data(), int(w_.size()), psi);
    copy_values<T, Device>(sw_.data(), int(sw_.size()), spsi_.data());
    copy_values<T, Device>(hw_.data(), int(hw_.size()), hpsi_.data());
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::build_small_subspace(
    const T *psi,
    const int first,
    const int count,
    const int nblk,
    SmallSubspace &subspace) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "build_small_subspace");
    const int dim = nblk * count;
    const int matrix_size = dim * dim;
    subspace.k.resize(matrix_size);
    subspace.m.resize(matrix_size);
    subspace.eval.resize(dim);

    const int offset = first * ld_psi_;
    const int block_size = count * ld_psi_;
    const int basis_size = dim * ld_psi_;
    const std::function<void(const T *, const Workspace &, const Workspace &, Workspace &)> pack =
        [&](const T *states, const Workspace &residuals, const Workspace &directions, Workspace &basis)
    {
        basis.resize(basis_size);
        const T *state = states + offset;
        const T *residual = residuals.data() + offset;
        T *correction = basis.data() + block_size;
        copy_values<T, Device>(state, block_size, basis.data());
        copy_values<T, Device>(residual, block_size, correction);
        if (nblk == 3)
        {
            const T *direction = directions.data() + offset;
            T *previous = correction + block_size;
            copy_values<T, Device>(direction, block_size, previous);
        }
    };
    pack(psi, w_, p_, subspace.basis);
    pack(hpsi_.data(), hw_, hp_, subspace.hbasis);
    pack(spsi_.data(), sw_, sp_, subspace.sbasis);

    // Small residuals make the projected overlap nearly singular. Normalize
    // the packed W and P columns in place, leaving the state block unchanged.
    const int direction_count = dim - count;
    T *directions = subspace.basis.data() + block_size;
    T *s_directions = subspace.sbasis.data() + block_size;
    T *h_directions = subspace.hbasis.data() + block_size;
    scale_to_unit_snorm(directions, s_directions, h_directions, direction_count);

    gram(subspace.basis.data(), subspace.hbasis.data(), dim, dim, subspace.k, dim);
    gram(subspace.basis.data(), subspace.sbasis.data(), dim, dim, subspace.m, dim);
    hermitize_projected(subspace.k, dim);
    hermitize_projected(subspace.m, dim);
}

template <typename T, typename Device>
int DiagoPPCG<T, Device>::solve_small_generalized(const int dim, const int nstates, SmallSubspace &subspace) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "solve_small_generalized");
    const std::vector<T> k0 = subspace.k;
    const std::vector<T> m0 = subspace.m;

    // A nearly dependent local basis makes the generalized solve unstable
    // even when LAPACK accepts M as positive definite.  Work in the retained
    // eigenspace of M and map the Ritz vectors back to the original basis.
    std::vector<T> overlap_eigenvectors = m0;
    std::vector<Real> overlap_eigenvalues(dim);
    bool local_rank_truncation_succeeded = false;
    int retained_count = 0;
    try
    {
        container::kernels::lapack_heevd<T, container::DEVICE_CPU>()(
            dim, overlap_eigenvectors.data(), dim, overlap_eigenvalues.data());

        const Real largest_overlap_eigenvalue = std::max(overlap_eigenvalues.back(), Real(0));
        const Real precision_floor = Real(10) * std::numeric_limits<Real>::epsilon();
        // Discard numerically dependent directions in the local overlap spectrum.
        const Real minimum_relative_overlap = Real(1.0e-8);
        const Real relative_rank_threshold = std::max(minimum_relative_overlap, precision_floor);
        const Real overlap_cutoff = largest_overlap_eigenvalue * relative_rank_threshold;
        std::vector<int> retained_indices;
        retained_indices.reserve(dim);
        for (int i = 0; i < dim; ++i)
        {
            if (overlap_eigenvalues[i] > overlap_cutoff)
            {
                retained_indices.push_back(i);
            }
        }

        const int retained_dim = int(retained_indices.size());
        if (retained_dim >= nstates && retained_dim < dim)
        {
            std::vector<T> retained_basis(dim * retained_dim, T(0));
            for (int j = 0; j < retained_dim; ++j)
            {
                const int source_index = retained_indices[j];
                const Real scale = Real(1) / std::sqrt(overlap_eigenvalues[source_index]);
                for (int row = 0; row < dim; ++row)
                {
                    retained_basis[row + j * dim] = overlap_eigenvectors[row + source_index * dim] * scale;
                }
            }

            // Q = U_r Lambda_r^(-1/2) orthonormalizes the retained overlap
            // subspace.  Use BLAS for Q^H K Q rather than a four-index
            // contraction: the latter becomes prohibitively expensive when
            // the first global correction contains many nearly dependent
            // residual directions.
            const T one = T(1);
            const T zero = T(0);
            std::vector<T> projected_hamiltonian(dim * retained_dim, T(0));
            ModuleBase::gemm_op<T, base_device::DEVICE_CPU>()(
                'N', 'N', dim, retained_dim, dim, &one, k0.data(), dim, retained_basis.data(), dim, &zero,
                projected_hamiltonian.data(), dim);
            std::vector<T> reduced_hamiltonian(retained_dim * retained_dim, T(0));
            ModuleBase::gemm_op<T, base_device::DEVICE_CPU>()(
                'C', 'N', retained_dim, retained_dim, dim, &one, retained_basis.data(), dim,
                projected_hamiltonian.data(), dim, &zero, reduced_hamiltonian.data(), retained_dim);
            hermitize_projected(reduced_hamiltonian, retained_dim);

            std::vector<Real> reduced_eigenvalues(retained_dim);
            container::kernels::lapack_heevd<T, container::DEVICE_CPU>()(
                retained_dim, reduced_hamiltonian.data(), retained_dim, reduced_eigenvalues.data());

            std::fill(subspace.k.begin(), subspace.k.end(), T(0));
            std::copy_n(reduced_eigenvalues.data(), retained_dim, subspace.eval.data());
            ModuleBase::gemm_op<T, base_device::DEVICE_CPU>()(
                'N', 'N', dim, retained_dim, retained_dim, &one, retained_basis.data(), dim, reduced_hamiltonian.data(),
                retained_dim, &zero, subspace.k.data(), dim);
            local_rank_truncation_succeeded = true;
            retained_count = retained_dim;
        }
    }
    catch (const std::runtime_error &)
    {
        // The shifted generalized solve below remains the fallback.
    }
    if (all_pool_operations_succeeded(local_rank_truncation_succeeded))
    {
        return retained_count;
    }

    // Try with increasing diagonal shifts; fall back to identity (no update)
    // if the subspace is too ill-conditioned.  sygvd modifies both matrices
    // in-place before it may fail.
    const Real shifts[] = {Real(0.0), Real(1.0e-10), Real(1.0e-8), Real(1.0e-6)};
    for (const Real shift : shifts)
    {
        subspace.k = k0;
        subspace.m = m0;
        for (int i = 0; i < dim; ++i)
        {
            subspace.m[i + i * dim] += T(shift);
        }

        bool local_sygvd_succeeded = false;
        try
        {
            HermitianLapack<T>::sygvd(dim, subspace.k.data(), subspace.m.data(), subspace.eval.data());
            local_sygvd_succeeded = true;
        }
        catch (const std::runtime_error &)
        {
            // Try the next diagonal shift.
        }
        if (all_pool_operations_succeeded(local_sygvd_succeeded))
        {
            return dim;
        }
    }
    // All attempts failed — set eigenvectors to identity (no update).
    const Real minimum_overlap = Real(1.0e-30);
    std::fill(subspace.k.begin(), subspace.k.end(), T(0));
    for (int i = 0; i < dim; ++i)
    {
        subspace.k[i + i * dim] = T(1);
        subspace.eval[i] =
            Real(std::real(k0[i + i * dim])) / std::max(Real(std::real(m0[i + i * dim])), minimum_overlap);
    }
    return 0;
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::build_startup_global_subspace(
    const std::complex<float> *psi,
    Workspace &w_active,
    Workspace &sw_active,
    Workspace &hw_active,
    const int active_count,
    SmallSubspace &subspace);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::update_startup_global_subspace(
    std::complex<float> *psi,
    const Workspace &w_active,
    const Workspace &sw_active,
    const Workspace &hw_active,
    const int active_count,
    const SmallSubspace &subspace);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::build_small_subspace(
    const std::complex<float> *psi,
    const int first,
    const int count,
    const int nblk,
    SmallSubspace &subspace) const;
template int DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::solve_small_generalized(
    const int dim, const int nstates, SmallSubspace &subspace) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::build_startup_global_subspace(
    const std::complex<double> *psi,
    Workspace &w_active,
    Workspace &sw_active,
    Workspace &hw_active,
    const int active_count,
    SmallSubspace &subspace);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::update_startup_global_subspace(
    std::complex<double> *psi,
    const Workspace &w_active,
    const Workspace &sw_active,
    const Workspace &hw_active,
    const int active_count,
    const SmallSubspace &subspace);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::build_small_subspace(
    const std::complex<double> *psi,
    const int first,
    const int count,
    const int nblk,
    SmallSubspace &subspace) const;
template int DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::solve_small_generalized(
    const int dim, const int nstates, SmallSubspace &subspace) const;
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::build_startup_global_subspace(
    const std::complex<float> *psi,
    Workspace &w_active,
    Workspace &sw_active,
    Workspace &hw_active,
    const int active_count,
    SmallSubspace &subspace);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::update_startup_global_subspace(
    std::complex<float> *psi,
    const Workspace &w_active,
    const Workspace &sw_active,
    const Workspace &hw_active,
    const int active_count,
    const SmallSubspace &subspace);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::build_small_subspace(
    const std::complex<float> *psi,
    const int first,
    const int count,
    const int nblk,
    SmallSubspace &subspace) const;
template int DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::solve_small_generalized(
    const int dim, const int nstates, SmallSubspace &subspace) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::build_startup_global_subspace(
    const std::complex<double> *psi,
    Workspace &w_active,
    Workspace &sw_active,
    Workspace &hw_active,
    const int active_count,
    SmallSubspace &subspace);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::update_startup_global_subspace(
    std::complex<double> *psi,
    const Workspace &w_active,
    const Workspace &sw_active,
    const Workspace &hw_active,
    const int active_count,
    const SmallSubspace &subspace);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::build_small_subspace(
    const std::complex<double> *psi,
    const int first,
    const int count,
    const int nblk,
    SmallSubspace &subspace) const;
template int DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::solve_small_generalized(
    const int dim, const int nstates, SmallSubspace &subspace) const;
#endif

} // namespace hsolver
