#include "ppcg_internal.h"

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::project_against(
    const T *basis,
    const T *sbasis,
    const T *hbasis,
    const std::vector<int> &basis_cols,
    Workspace &x,
    Workspace &sx,
    Workspace *hx,
    const std::vector<int> &x_cols) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "project_against");
    if (basis_cols.empty() || x_cols.empty())
    {
        return;
    }

    const int nbasis = int(basis_cols.size());
    const int nx = int(x_cols.size());

    int x_first = 0;
    const bool contiguous_x = ppcg_contiguous_cols(x_cols, x_first);

    Workspace x_l;
    Workspace sx_l;
    Workspace hx_l;
    T *x_data = x.data() + x_first * ld_psi_;
    T *sx_data = sx.data() + x_first * ld_psi_;
    T *hx_data = hx == nullptr ? nullptr : hx->data() + x_first * ld_psi_;
    if (!contiguous_x)
    {
        x_l.reserve(ld_psi_ * nx);
        sx_l.reserve(ld_psi_ * nx);
        copy_cols(x.data(), x_cols, x_l);
        copy_cols(sx.data(), x_cols, sx_l);
        x_data = x_l.data();
        sx_data = sx_l.data();
        if (hx != nullptr)
        {
            copy_cols(hx->data(), x_cols, hx_l);
            hx_data = hx_l.data();
        }
    }

    int basis_first = 0;
    const bool contiguous_basis = ppcg_contiguous_cols(basis_cols, basis_first);

    Workspace basis_l;
    Workspace sbasis_l;
    Workspace hbasis_l;
    const T *basis_data = basis + basis_first * ld_psi_;
    const T *sbasis_data = sbasis + basis_first * ld_psi_;
    const T *hbasis_data = hbasis == nullptr ? nullptr : hbasis + basis_first * ld_psi_;
    if (!contiguous_basis)
    {
        basis_l.reserve(ld_psi_ * nbasis);
        sbasis_l.reserve(ld_psi_ * nbasis);
        copy_cols(basis, basis_cols, basis_l);
        copy_cols(sbasis, basis_cols, sbasis_l);
        basis_data = basis_l.data();
        sbasis_data = sbasis_l.data();
        if (hx != nullptr)
        {
            copy_cols(hbasis, basis_cols, hbasis_l);
            hbasis_data = hbasis_l.data();
        }
    }

    std::vector<T> coeff(nbasis * nx, T(0));
    gram(basis_data, sx_data, nbasis, nx, coeff, nbasis);

    const int coefficient_count = nbasis * nx;
    Workspace device_coeff = upload_values<T, Device>(coeff.data(), coefficient_count);
    const T minus_one = T(-1);
    const T one = T(1);
    ModuleBase::gemm_op<T, Device>()(
        'N', 'N', n_dim_, nx, nbasis, &minus_one, basis_data, ld_psi_, device_coeff.data(), nbasis, &one, x_data,
        ld_psi_);
    ModuleBase::gemm_op<T, Device>()(
        'N', 'N', n_dim_, nx, nbasis, &minus_one, sbasis_data, ld_psi_, device_coeff.data(), nbasis, &one, sx_data,
        ld_psi_);
    if (hx != nullptr)
    {
        // H(x-X*C) = Hx-HX*C; the same coefficients update all three images.
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, nx, nbasis, &minus_one, hbasis_data, ld_psi_, device_coeff.data(), nbasis, &one, hx_data,
            ld_psi_);
    }

    if (!contiguous_x)
    {
        scatter_cols(x.data(), x_cols, x_l);
        scatter_cols(sx.data(), x_cols, sx_l);
        if (hx != nullptr)
        {
            scatter_cols(hx->data(), x_cols, hx_l);
        }
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::project_search_directions(
    const HSOperator<T, Device> &op,
    const T *psi,
    const std::vector<int> &all_cols,
    const std::vector<int> &active_cols)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "project_search_directions");
    const int nactive = int(active_cols.size());
    std::vector<double> norms(2 * n_band_, 0.0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, n_band_, p_.data(), p_.data(), norms.data());
    project_against(psi, spsi_.data(), hpsi_.data(), all_cols, p_, sp_, &hp_, active_cols);
    double *projected_norms = norms.data() + n_band_;
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, n_band_, p_.data(), p_.data(), projected_norms);
    const int norm_count = int(norms.size());
    Parallel_Reduce::reduce_pool(norms.data(), norm_count);
    std::vector<int> refresh_cols;
    for (int j = 0; j < nactive; ++j)
    {
        const int column = active_cols[j];
        if (norms[column] == 0.0 || norms[n_band_ + column] == 0.0)
        {
            const int offset = active_cols[j] * ld_psi_;
            T *p_column = p_.data() + offset;
            zero_values<T, Device>(p_column, ld_psi_);
            T *sp_column = sp_.data() + offset;
            zero_values<T, Device>(sp_column, ld_psi_);
            T *hp_column = hp_.data() + offset;
            zero_values<T, Device>(hp_column, ld_psi_);
            continue;
        }
        // A strongly reduced P suffers cancellation in HP-HX*C and SP-SX*C.
        // Normalizing that tiny P would amplify the absolute image error.
        // Refresh only these columns; reduction gives every rank one selection.
        if (norms[n_band_ + column] < 0.5 * norms[column])
        {
            refresh_cols.push_back(active_cols[j]);
        }
    }
    if (!refresh_cols.empty())
    {
        Workspace projected;
        copy_cols(p_.data(), refresh_cols, projected);
        Workspace hprojected(projected.size(), T(0));
        Workspace sprojected(projected.size(), T(0));
        const int refresh_count = int(refresh_cols.size());
        apply_h(op, projected.data(), hprojected.data(), refresh_count);
        apply_s(op, projected.data(), sprojected.data(), refresh_count);
        scatter_cols(hp_.data(), refresh_cols, hprojected);
        scatter_cols(sp_.data(), refresh_cols, sprojected);
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::scale_to_unit_snorm(
    T *x,
    T *sx,
    T *hx,
    const int ncols) const
{
    const Real squared_snorm_floor = Real(1.0e-30);
    const Real minimum_snorm = Real(1.0e-15);
    std::vector<double> inverse_snorm(ncols, 0.0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, ncols, x, sx, inverse_snorm.data());
    Parallel_Reduce::reduce_pool(inverse_snorm.data(), ncols);
    for (int j = 0; j < ncols; ++j)
    {
        const Real snorm = std::sqrt(std::max(Real(inverse_snorm[j]), squared_snorm_floor));
        inverse_snorm[j] = snorm > minimum_snorm ? double(Real(1) / snorm) : 1.0;
    }
    typename PPCGWorkspaceType<double, Device>::type scales =
        upload_values<double, Device>(inverse_snorm.data(), ncols);
    PPCGVectorOps<T, Device>::scale_columns(n_dim_, ld_psi_, ncols, scales.data(), x, sx, hx);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::hermitize_projected(std::vector<T> &matrix, const int dim) const
{
    for (int j = 0; j < dim; ++j)
    {
        matrix[j + j * dim] = T(std::real(matrix[j + j * dim]), 0);
        for (int i = j + 1; i < dim; ++i)
        {
            const T value = (matrix[i + j * dim] + std::conj(matrix[j + i * dim])) * Real(0.5);
            matrix[i + j * dim] = value;
            matrix[j + i * dim] = std::conj(value);
        }
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::insert_startup_gram_block(
    const T *left,
    const T *right,
    const int row_count,
    const int column_count,
    const int row_offset,
    const int column_offset,
    const int matrix_dim,
    std::vector<T> &matrix,
    std::vector<T> &workspace) const
{
    gram(left, right, row_count, column_count, workspace, row_count);
    T *destination = matrix.data() + row_offset + column_offset * matrix_dim;
    ModuleBase::matrixCopy<T, base_device::DEVICE_CPU>()(
        column_count, row_count, workspace.data(), row_count, destination, matrix_dim);
}

template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::project_against(
    const std::complex<float> *basis,
    const std::complex<float> *sbasis,
    const std::complex<float> *hbasis,
    const std::vector<int> &basis_cols,
    Workspace &x,
    Workspace &sx,
    Workspace *hx,
    const std::vector<int> &x_cols) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::project_search_directions(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    const std::complex<float> *psi,
    const std::vector<int> &all_cols,
    const std::vector<int> &active_cols);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::scale_to_unit_snorm(
    std::complex<float> *x,
    std::complex<float> *sx,
    std::complex<float> *hx,
    const int ncols) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::hermitize_projected(
    std::vector<std::complex<float>> &matrix, const int dim) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::insert_startup_gram_block(
    const std::complex<float> *left,
    const std::complex<float> *right,
    const int row_count,
    const int column_count,
    const int row_offset,
    const int column_offset,
    const int matrix_dim,
    std::vector<std::complex<float>> &matrix,
    std::vector<std::complex<float>> &workspace) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::project_against(
    const std::complex<double> *basis,
    const std::complex<double> *sbasis,
    const std::complex<double> *hbasis,
    const std::vector<int> &basis_cols,
    Workspace &x,
    Workspace &sx,
    Workspace *hx,
    const std::vector<int> &x_cols) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::project_search_directions(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    const std::complex<double> *psi,
    const std::vector<int> &all_cols,
    const std::vector<int> &active_cols);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::scale_to_unit_snorm(
    std::complex<double> *x,
    std::complex<double> *sx,
    std::complex<double> *hx,
    const int ncols) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::hermitize_projected(
    std::vector<std::complex<double>> &matrix, const int dim) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::insert_startup_gram_block(
    const std::complex<double> *left,
    const std::complex<double> *right,
    const int row_count,
    const int column_count,
    const int row_offset,
    const int column_offset,
    const int matrix_dim,
    std::vector<std::complex<double>> &matrix,
    std::vector<std::complex<double>> &workspace) const;
#ifdef __CUDA
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::project_against(
    const std::complex<float> *basis,
    const std::complex<float> *sbasis,
    const std::complex<float> *hbasis,
    const std::vector<int> &basis_cols,
    Workspace &x,
    Workspace &sx,
    Workspace *hx,
    const std::vector<int> &x_cols) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::project_search_directions(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    const std::complex<float> *psi,
    const std::vector<int> &all_cols,
    const std::vector<int> &active_cols);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::scale_to_unit_snorm(
    std::complex<float> *x,
    std::complex<float> *sx,
    std::complex<float> *hx,
    const int ncols) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::hermitize_projected(
    std::vector<std::complex<float>> &matrix, const int dim) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::insert_startup_gram_block(
    const std::complex<float> *left,
    const std::complex<float> *right,
    const int row_count,
    const int column_count,
    const int row_offset,
    const int column_offset,
    const int matrix_dim,
    std::vector<std::complex<float>> &matrix,
    std::vector<std::complex<float>> &workspace) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::project_against(
    const std::complex<double> *basis,
    const std::complex<double> *sbasis,
    const std::complex<double> *hbasis,
    const std::vector<int> &basis_cols,
    Workspace &x,
    Workspace &sx,
    Workspace *hx,
    const std::vector<int> &x_cols) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::project_search_directions(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    const std::complex<double> *psi,
    const std::vector<int> &all_cols,
    const std::vector<int> &active_cols);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::scale_to_unit_snorm(
    std::complex<double> *x,
    std::complex<double> *sx,
    std::complex<double> *hx,
    const int ncols) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::hermitize_projected(
    std::vector<std::complex<double>> &matrix, const int dim) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::insert_startup_gram_block(
    const std::complex<double> *left,
    const std::complex<double> *right,
    const int row_count,
    const int column_count,
    const int row_offset,
    const int column_offset,
    const int matrix_dim,
    std::vector<std::complex<double>> &matrix,
    std::vector<std::complex<double>> &workspace) const;
#endif

} // namespace hsolver
