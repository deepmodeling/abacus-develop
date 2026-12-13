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
    scale_to_unit_snorm(w_active, sw_active, hw_active, active_count);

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
    const std::vector<int> &cols,
    int nblk,
    SmallSubspace &subspace) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "build_small_subspace");
    const int l = int(cols.size());
    const int dim = nblk * l;
    subspace.k.resize(dim * dim);
    subspace.m.resize(dim * dim);
    subspace.eval.resize(dim);

    copy_cols(psi, cols, subspace.psi_l);
    copy_cols(spsi_.data(), cols, subspace.spsi_l);
    copy_cols(hpsi_.data(), cols, subspace.hpsi_l);
    copy_cols(w_.data(), cols, subspace.w_l);
    copy_cols(sw_.data(), cols, subspace.sw_l);
    copy_cols(hw_.data(), cols, subspace.hw_l);
    if (nblk >= 3)
    {
        copy_cols(p_.data(), cols, subspace.p_l);
        copy_cols(sp_.data(), cols, subspace.sp_l);
        copy_cols(hp_.data(), cols, subspace.hp_l);
    }

    // ---------------------------------------------------------------------------
    // Normalize w columns to unit S-norm for numerical stability.
    //
    // The w block of the Gram matrix M has entries O(||w||^2) which become
    // tiny when residuals are small, making M nearly singular and causing
    // sygvd to produce garbage eigenvectors.
    //
    // Scaling to unit S-norm keeps M well-conditioned (diagonal ~1) without
    // changing the subspace. The same scaled basis is reused in update_one_block.
    // ---------------------------------------------------------------------------
    scale_to_unit_snorm(subspace.w_l, subspace.sw_l, subspace.hw_l, l);
    if (nblk >= 3)
    {
        scale_to_unit_snorm(subspace.p_l, subspace.sp_l, subspace.hp_l, l);
    }

    std::function<void(const Workspace &, int, Workspace &)> copy_block =
        [&](const Workspace &src, const int col0, Workspace &dst)
    {
        T *destination = dst.data() + col0 * ld_psi_;
        const int count = ld_psi_ * l;
        copy_values<T, Device>(src.data(), count, destination);
    };

    const int basis_size = ld_psi_ * dim;
    subspace.basis.resize(basis_size);
    subspace.hbasis.resize(basis_size);
    subspace.sbasis.resize(basis_size);
    copy_block(subspace.psi_l, 0, subspace.basis);
    copy_block(subspace.hpsi_l, 0, subspace.hbasis);
    copy_block(subspace.spsi_l, 0, subspace.sbasis);
    copy_block(subspace.w_l, l, subspace.basis);
    copy_block(subspace.hw_l, l, subspace.hbasis);
    copy_block(subspace.sw_l, l, subspace.sbasis);
    if (nblk >= 3)
    {
        const int p_block_offset = 2 * l;
        copy_block(subspace.p_l, p_block_offset, subspace.basis);
        copy_block(subspace.hp_l, p_block_offset, subspace.hbasis);
        copy_block(subspace.sp_l, p_block_offset, subspace.sbasis);
    }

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
            for (int j = 0; j < retained_dim; ++j)
            {
                const Real diagonal_value = std::real(reduced_hamiltonian[j + j * retained_dim]);
                reduced_hamiltonian[j + j * retained_dim] = T(diagonal_value, Real(0));
                for (int i = 0; i < j; ++i)
                {
                    const T value = Real(0.5) * (reduced_hamiltonian[i + j * retained_dim] +
                                                    std::conj(reduced_hamiltonian[j + i * retained_dim]));
                    reduced_hamiltonian[i + j * retained_dim] = value;
                    reduced_hamiltonian[j + i * retained_dim] = std::conj(value);
                }
            }

            std::vector<Real> reduced_eigenvalues(retained_dim);
            container::kernels::lapack_heevd<T, container::DEVICE_CPU>()(
                retained_dim, reduced_hamiltonian.data(), retained_dim, reduced_eigenvalues.data());

            std::fill(subspace.k.begin(), subspace.k.end(), T(0));
            for (int state = 0; state < retained_dim; ++state)
            {
                subspace.eval[state] = reduced_eigenvalues[state];
            }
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
    const std::vector<int> &cols,
    int nblk,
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
    const std::vector<int> &cols,
    int nblk,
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
    const std::vector<int> &cols,
    int nblk,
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
    const std::vector<int> &cols,
    int nblk,
    SmallSubspace &subspace) const;
template int DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::solve_small_generalized(
    const int dim, const int nstates, SmallSubspace &subspace) const;
#endif

} // namespace hsolver
