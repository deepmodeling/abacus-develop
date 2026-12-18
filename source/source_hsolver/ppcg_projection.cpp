#include "ppcg_internal.h"
#include <functional>

namespace hsolver
{

template <typename T, typename Device>
void DiagoPPCG<T, Device>::project_against(
    const T *psi,
    T *x,
    T *sx,
    T *hx,
    const int count) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "project_against");
    std::vector<T> coeff;
    gram(psi, sx, n_band_, count, coeff, n_band_);
    const int coefficient_count = n_band_ * count;
    Workspace device_coeff = upload_values<T, Device>(coeff.data(), coefficient_count);
    const T minus_one = T(-1);
    const T one = T(1);
    const std::function<void(const T *, T *)> subtract = [&](const T *basis, T *values)
    {
        ModuleBase::gemm_op<T, Device>()(
            'N', 'N', n_dim_, count, n_band_, &minus_one, basis, ld_psi_, device_coeff.data(), n_band_, &one, values,
            ld_psi_);
    };
    subtract(psi, x);
    subtract(spsi_.data(), sx);
    if (hx != nullptr)
    {
        // H(x-X*C) = Hx-HX*C, with the same coefficients as for x and Sx.
        subtract(hpsi_.data(), hx);
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::project_search_directions(
    const HSOperator<T, Device> &op, const T *psi, const int first_active)
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "project_search_directions");
    const int nactive = n_band_ - first_active;
    const int start = first_active * ld_psi_;
    T *directions = p_.data() + start;
    T *s_directions = sp_.data() + start;
    T *h_directions = hp_.data() + start;
    const int norm_count = 2 * nactive;
    std::vector<double> norms(norm_count, 0.0);
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, nactive, directions, directions, norms.data());
    project_against(psi, directions, s_directions, h_directions, nactive);
    double *projected_norms = norms.data() + nactive;
    PPCGVectorOps<T, Device>::column_products(n_dim_, ld_psi_, nactive, directions, directions, projected_norms);
    Parallel_Reduce::reduce_pool(norms.data(), norm_count);
    std::vector<int> refresh_cols;
    for (int j = 0; j < nactive; ++j)
    {
        const int column = first_active + j;
        if (norms[j] == 0.0 || projected_norms[j] == 0.0)
        {
            const int offset = column * ld_psi_;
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
        if (projected_norms[j] < 0.5 * norms[j])
        {
            refresh_cols.push_back(column);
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
    const std::complex<float> *psi,
    std::complex<float> *x,
    std::complex<float> *sx,
    std::complex<float> *hx,
    const int count) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::project_search_directions(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op, const std::complex<float> *psi,
    const int first_active);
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
    const std::complex<double> *psi,
    std::complex<double> *x,
    std::complex<double> *sx,
    std::complex<double> *hx,
    const int count) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::project_search_directions(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op, const std::complex<double> *psi,
    const int first_active);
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
    const std::complex<float> *psi,
    std::complex<float> *x,
    std::complex<float> *sx,
    std::complex<float> *hx,
    const int count) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::project_search_directions(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op, const std::complex<float> *psi,
    const int first_active);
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
    const std::complex<double> *psi,
    std::complex<double> *x,
    std::complex<double> *sx,
    std::complex<double> *hx,
    const int count) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::project_search_directions(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op, const std::complex<double> *psi,
    const int first_active);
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
