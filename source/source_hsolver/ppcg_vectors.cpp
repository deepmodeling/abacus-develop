#include "module_linalg/kernels/linear_op.h"
#include "ppcg_internal.h"
#include <type_traits>

namespace hsolver
{

bool ppcg_workspace_dimensions_valid(
    const int ld_psi,
    const int nband,
    const int dim,
    const int sbsize)
{
    if (ld_psi <= 0 || nband <= 0 || dim <= 0 || dim > ld_psi)
    {
        return false;
    }
    const long long limit = std::numeric_limits<int>::max();
    const int bounded_sbsize = std::min(nband, sbsize);
    const int block_size = std::max(1, bounded_sbsize);
    if (static_cast<long long>(nband) > limit / ld_psi || block_size > limit / 3 || nband > limit / 3)
    {
        return false;
    }
    // The largest local basis holds [X, W, P]. Startup correction can hold
    // [X, W], while discarded directions can add up to 2*nband columns during
    // root recovery. The expanded recovery solve therefore reaches 3*nband.
    const long long local_dim = 3LL * block_size;
    const long long recovery_dim = 3LL * nband;
    if (local_dim > limit / ld_psi || recovery_dim > limit / ld_psi)
    {
        return false;
    }
    long long projected_dim = std::max(local_dim, recovery_dim);
    if (block_size < nband)
    {
        const long long startup_dim = 2LL * nband;
        projected_dim = std::max(projected_dim, startup_dim);
    }
    const long long matrix_size = projected_dim * projected_dim;
    const long long linear_workspace = 1 + 6 * projected_dim;
    if (matrix_size > limit || linear_workspace > limit)
    {
        return false;
    }
    // lapack_heevd/hegvd additionally form 1+6*d+2*d*d in int arithmetic.
    return matrix_size <= (limit - linear_workspace) / 2;
}

template <typename T, typename Device>
DiagoPPCG<T, Device>::DiagoPPCG(
    const Real &diag_thr,
    const int &diag_iter_max,
    const int &sbsize,
    const int &rr_step)
    : maxiter_(diag_iter_max), sbsize_(sbsize), rr_step_(rr_step), diag_thr_(diag_thr)
{
    sbsize_ = std::max(1, sbsize_);
    rr_step_ = std::max(1, rr_step_);
    const Real minimum_diagonalization_threshold = Real(1.0e-14);
    diag_thr_ = std::max(diag_thr_, minimum_diagonalization_threshold);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::validate_input(
    const T *psi_in,
    const Real *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const Real *prec) const
{
    std::string local_error;
    try
    {
        if (psi_in == nullptr || eigenvalue_in == nullptr)
        {
            throw std::invalid_argument("PPCG: psi/eigenvalue pointer is null.");
        }
        if (prec == nullptr)
        {
            throw std::invalid_argument("PPCG: preconditioner pointer is null.");
        }
        if (ld_psi_ <= 0 || n_band_ <= 0 || n_dim_ <= 0)
        {
            throw std::invalid_argument("PPCG: invalid dimensions.");
        }
        if (n_dim_ > ld_psi_)
        {
            throw std::invalid_argument("PPCG: dim must not exceed ld_psi.");
        }
        if (!ppcg_workspace_dimensions_valid(ld_psi_, n_band_, n_dim_, sbsize_))
        {
            throw std::invalid_argument("PPCG: workspace dimensions exceed integer indexing or LAPACK limits.");
        }
        if (ethr_band.size() < size_t(n_band_))
        {
            throw std::invalid_argument("PPCG: ethr_band size is smaller than nband.");
        }
        for (int i = 0; i < n_band_; ++i)
        {
            if (!std::isfinite(ethr_band[i]))
            {
                throw std::invalid_argument("PPCG: ethr_band contains non-finite value.");
            }
        }
        for (int i = 0; i < n_dim_; ++i)
        {
            if (!std::isfinite(prec[i]))
            {
                throw std::invalid_argument("PPCG: preconditioner contains non-finite value.");
            }
        }
    }
    catch (const std::invalid_argument &error)
    {
        local_error = error.what();
    }
    // All pool ranks must reject the call before any rank enters an operator
    // callback or Gram-matrix collective, even if only one input is invalid.
    const bool local_success = local_error.empty();
    if (!all_pool_operations_succeeded(local_success))
    {
        if (local_error.empty())
        {
            local_error = "PPCG: invalid input on another rank in the MPI pool.";
        }
        throw std::invalid_argument(local_error);
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::apply_h(
    const HSOperator<T, Device> &op,
    T *psi_in,
    T *hpsi_out,
    int ncol) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "apply_h");
    op.hpsi(psi_in, hpsi_out, ld_psi_, ncol);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::apply_s(
    const HSOperator<T, Device> &op,
    T *psi_in,
    T *spsi_out,
    int ncol) const
{
    const ModuleBase::timer::Scope timer("DiagoPPCG", "apply_s");
    op.spsi(psi_in, spsi_out, ld_psi_, ncol);
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::gram(
    const T *mat_a,
    const T *mat_b,
    int ncol_a,
    int ncol_b,
    std::vector<T> &out,
    int ld_out) const
{
    const int reduction_count = ld_out * ncol_b;
    out.resize(reduction_count);
    Workspace projected(reduction_count, T(0));
    const T one = T(1);
    const T zero = T(0);
    ModuleBase::gemm_op<T, Device>()(
        'C', 'N', ncol_a, ncol_b, n_dim_, &one, mat_a, ld_psi_, mat_b, ld_psi_, &zero, projected.data(), ld_out);
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, Device>()(
        out.data(), projected.data(), reduction_count);
    Parallel_Reduce::reduce_pool(out.data(), reduction_count);
}

template <typename T, typename Device>
const int *DiagoPPCG<T, Device>::column_map(const int *columns, const int count)
{
    // Both callers collect distinct columns in increasing order. A contiguous
    // range needs only the first offset, with no index copy or gather kernel.
    if (columns[count - 1] - columns[0] == count - 1)
    {
        return nullptr;
    }
    if (std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        return columns;
    }
    if (int(column_indices_.size()) < count)
    {
        column_indices_.resize(count);
    }
    base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>()(
        column_indices_.data(), columns, count);
    return column_indices_.data();
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::refresh_images(
    const HSOperator<T, Device> &op,
    Workspace &vectors,
    Workspace &hvectors,
    Workspace &svectors,
    const std::vector<int> &columns)
{
    // Discarded candidates can outnumber the target bands. Bound each H/S batch.
    const int total = int(columns.size());
    OperatorBlock packed;
    for (int start = 0; start < total; start += n_band_)
    {
        const int count = std::min(n_band_, total - start);
        const int size = ld_psi_ * count;
        const int *selected = columns.data() + start;
        const int *map = column_map(selected, count);
        if (map == nullptr)
        {
            const int offset = selected[0] * ld_psi_;
            T *x = vectors.data() + offset;
            T *hx = hvectors.data() + offset;
            T *sx = svectors.data() + offset;
            zero_values<T, Device>(hx, size);
            zero_values<T, Device>(sx, size);
            apply_h(op, x, hx, count);
            apply_s(op, x, sx, count);
            continue;
        }

        packed.vectors.resize(size);
        packed.hvectors.assign(size, T(0));
        packed.svectors.assign(size, T(0));
        linear_op<T, Device> transfer;
        transfer.gather(ld_psi_, ld_psi_, count, 1, 0, vectors.data(), packed.vectors.data(), map);
        apply_h(op, packed.vectors.data(), packed.hvectors.data(), count);
        apply_s(op, packed.vectors.data(), packed.svectors.data(), count);
        transfer.scatter(ld_psi_, ld_psi_, count, packed.hvectors.data(), hvectors.data(), map);
        transfer.scatter(ld_psi_, ld_psi_, count, packed.svectors.data(), svectors.data(), map);
    }
}

template <typename T, typename Device>
void DiagoPPCG<T, Device>::retain_columns(OperatorBlock &block, const std::vector<int> &columns)
{
    const int count = int(columns.size());
    const int size = ld_psi_ * count;
    if (size == int(block.vectors.size()))
    {
        return;
    }
    if (count == 0)
    {
        block = OperatorBlock{};
        return;
    }
    const int *map = column_map(columns.data(), count);
    for (Workspace *values : {&block.vectors, &block.hvectors, &block.svectors})
    {
        Workspace selected(size, T(0));
        if (map == nullptr)
        {
            const T *source = values->data() + columns.front() * ld_psi_;
            copy_values<T, Device>(source, size, selected.data());
        }
        else
        {
            linear_op<T, Device>().gather(ld_psi_, ld_psi_, count, 1, 0, values->data(), selected.data(), map);
        }
        *values = std::move(selected);
    }
}

template DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::DiagoPPCG(
    const float &diag_thr,
    const int &diag_iter_max,
    const int &sbsize,
    const int &rr_step);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::validate_input(
    const std::complex<float> *psi_in,
    const float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const float *prec) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::apply_h(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi_in,
    std::complex<float> *hpsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::apply_s(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    std::complex<float> *psi_in,
    std::complex<float> *spsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::gram(
    const std::complex<float> *mat_a,
    const std::complex<float> *mat_b,
    int ncol_a,
    int ncol_b,
    std::vector<std::complex<float>> &out,
    int ld_out) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::refresh_images(
    const HSOperator<std::complex<float>, base_device::DEVICE_CPU> &op,
    Workspace &vectors,
    Workspace &hvectors,
    Workspace &svectors,
    const std::vector<int> &columns);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_CPU>::retain_columns(
    OperatorBlock &block, const std::vector<int> &columns);
template DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::DiagoPPCG(
    const double &diag_thr,
    const int &diag_iter_max,
    const int &sbsize,
    const int &rr_step);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::validate_input(
    const std::complex<double> *psi_in,
    const double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const double *prec) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::apply_h(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi_in,
    std::complex<double> *hpsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::apply_s(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    std::complex<double> *psi_in,
    std::complex<double> *spsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::gram(
    const std::complex<double> *mat_a,
    const std::complex<double> *mat_b,
    int ncol_a,
    int ncol_b,
    std::vector<std::complex<double>> &out,
    int ld_out) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::refresh_images(
    const HSOperator<std::complex<double>, base_device::DEVICE_CPU> &op,
    Workspace &vectors,
    Workspace &hvectors,
    Workspace &svectors,
    const std::vector<int> &columns);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_CPU>::retain_columns(
    OperatorBlock &block, const std::vector<int> &columns);
#ifdef __CUDA
template DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::DiagoPPCG(
    const float &diag_thr,
    const int &diag_iter_max,
    const int &sbsize,
    const int &rr_step);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::validate_input(
    const std::complex<float> *psi_in,
    const float *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const float *prec) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::apply_h(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi_in,
    std::complex<float> *hpsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::apply_s(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    std::complex<float> *psi_in,
    std::complex<float> *spsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::gram(
    const std::complex<float> *mat_a,
    const std::complex<float> *mat_b,
    int ncol_a,
    int ncol_b,
    std::vector<std::complex<float>> &out,
    int ld_out) const;
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::refresh_images(
    const HSOperator<std::complex<float>, base_device::DEVICE_GPU> &op,
    Workspace &vectors,
    Workspace &hvectors,
    Workspace &svectors,
    const std::vector<int> &columns);
template void DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::retain_columns(
    OperatorBlock &block, const std::vector<int> &columns);
template DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::DiagoPPCG(
    const double &diag_thr,
    const int &diag_iter_max,
    const int &sbsize,
    const int &rr_step);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::validate_input(
    const std::complex<double> *psi_in,
    const double *eigenvalue_in,
    const std::vector<double> &ethr_band,
    const double *prec) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::apply_h(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi_in,
    std::complex<double> *hpsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::apply_s(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    std::complex<double> *psi_in,
    std::complex<double> *spsi_out,
    int ncol) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::gram(
    const std::complex<double> *mat_a,
    const std::complex<double> *mat_b,
    int ncol_a,
    int ncol_b,
    std::vector<std::complex<double>> &out,
    int ld_out) const;
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::refresh_images(
    const HSOperator<std::complex<double>, base_device::DEVICE_GPU> &op,
    Workspace &vectors,
    Workspace &hvectors,
    Workspace &svectors,
    const std::vector<int> &columns);
template void DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::retain_columns(
    OperatorBlock &block, const std::vector<int> &columns);
#endif

#ifdef __ROCM
template DiagoPPCG<std::complex<float>, base_device::DEVICE_GPU>::DiagoPPCG(
    const float &,
    const int &,
    const int &,
    const int &);
template DiagoPPCG<std::complex<double>, base_device::DEVICE_GPU>::DiagoPPCG(
    const double &,
    const int &,
    const int &,
    const int &);
#endif

} // namespace hsolver
