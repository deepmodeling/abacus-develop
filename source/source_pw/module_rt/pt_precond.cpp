#include "source_pw/module_rt/pt_precond.h"

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/module_container/base/third_party/blas.h"
#include "source_base/module_container/base/third_party/lapack.h"
#include "source_base/parallel_device.h"
#include "source_base/tool_quit.h"
#include "source_hsolver/module_linalg/kernels/linear_op.h"
#include "source_pw/module_rt/kernels/pt_op.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace hsolver
{
namespace
{
using Wide = std::complex<double>;
using CPU = base_device::DEVICE_CPU;

// Retain independent Gram eigenvectors and scale their columns by the inverse singular values.
int orth_basis(
    ct::Tensor *gram,
    int n,
    double min_norm,
    const diag_comm_info &comm)
{
    ct::Tensor spectrum(ct::DataType::DT_DOUBLE, {n});
    double *values = spectrum.data<double>();
    pt::eigensystem(n, comm, gram, values);
    const double roundoff = n * std::numeric_limits<double>::epsilon() * values[n - 1];
    const double cutoff = std::max(min_norm * min_norm, roundoff);
    Wide *basis = gram->data<Wide>();
    int rank = 0;
    for (int j = 0; j < n; ++j)
    {
        if (values[j] > cutoff)
        {
            const double weight = 1.0 / std::sqrt(values[j]);
            for (int i = 0; i < n; ++i)
            {
                basis[i + rank * n] = weight * basis[i + j * n];
            }
            ++rank;
        }
    }
    return rank;
}

void embed_group(
    const Wide *block,
    const std::vector<int> &group,
    int rank,
    int bands,
    Wide *columns)
{
    const int n = group.size();
    for (int j = 0; j < rank; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            columns[group[i] + j * bands] = block[i + j * n];
        }
    }
}

void cholesky(int n, Wide *a)
{
    int info = 0;
    ct::lapackConnector::potrf('U', n, a, n, info);
    if (info != 0)
    {
        throw std::runtime_error(
            "PT-CN: Cholesky factorization of the recycled Gram matrix failed with info = " + std::to_string(info));
    }
}

void schur(int n, Wide *t, Wide *q)
{
    ct::Tensor spectrum(ct::DataType::DT_COMPLEX_DOUBLE, {n});
    ct::Tensor real_work(ct::DataType::DT_DOUBLE, {n});
    Wide *values = spectrum.data<Wide>();
    double *rw = real_work.data<double>();
    Wide query(0);
    int info = 0;
    ct::lapackConnector::gees(n, t, values, q, &query, -1, rw, &info);
    if (info != 0)
    {
        throw std::runtime_error("PT-CN: Schur workspace query failed with info = " + std::to_string(info));
    }
    const int size = static_cast<int>(query.real());
    ct::Tensor work(ct::DataType::DT_COMPLEX_DOUBLE, {size});
    ct::lapackConnector::gees(n, t, values, q, work.data<Wide>(), size, rw, &info);
    if (info != 0)
    {
        throw std::runtime_error(
            "PT-CN: Schur decomposition of the shifted least-squares system failed with info = " +
            std::to_string(info));
    }
}

// A = Z + i alpha Y, B = i Z, with Y centered by the group mean shift. U^H U = B^H B and V^H V = A^H A.
// Normalize Z in the small space to retain the actual metric of the stored directions.
void linearize(
    int r,
    const Wide *gram,
    double alpha,
    Wide *u,
    Wide *v,
    Wide *matrix)
{
    const int n = 2 * r;
    const Wide one(1);
    const Wide coeff(0, alpha);
    for (int j = 0; j < r; ++j)
    {
        for (int i = 0; i < r; ++i)
        {
            const int k = i + j * n;
            const Wide s = gram[k];
            const Wide xy = gram[k + r * n];
            const Wide yx = gram[k + r];
            const Wide yy = gram[k + r * n + r];
            u[i + j * r] = s;
            v[i + j * r] = s + coeff * (xy - yx) + alpha * alpha * yy;
            matrix[k] = alpha * (xy + yx);
        }
    }
    cholesky(r, u);
    cholesky(r, v);
    // M = [U^-H (A^H B + B^H A) U^-1, -R^H; R, 0], R = V U^-1.
    ct::BlasConnector::trsm('L', 'U', 'C', 'N', r, r, one, u, r, matrix, n);
    for (int j = 0; j < r; ++j)
    {
        for (int i = 0; i < r; ++i)
        {
            matrix[r + i + j * n] = i <= j ? v[i + j * r] : Wide(0);
            matrix[r + i + (j + r) * n] = Wide(0);
        }
    }
    ct::BlasConnector::trsm('R', 'U', 'N', 'N', n, r, one, u, r, matrix, n);
    for (int j = 0; j < r; ++j)
    {
        for (int i = 0; i < r; ++i)
        {
            matrix[i + (r + j) * n] = -std::conj(matrix[r + j + i * n]);
        }
    }
}

// Combine the Schur vectors and triangular solves into two reusable projections.
void projections(
    int r,
    const Wide *q,
    const Wide *u,
    const Wide *v,
    double alpha,
    Wide *in,
    Wide *out)
{
    const int n = 2 * r;
    const Wide one(1);
    const Wide minus_i(0, -1);
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            in[i + j * n] = std::conj(q[j + i * n]);
        }
        std::copy_n(q + j * n, r, out + j * r);
    }
    ct::BlasConnector::trsm('L', 'U', 'N', 'N', r, n, one, u, r, out, r);
    ct::BlasConnector::trsm('R', 'U', 'C', 'N', n, r, minus_i, u, r, in, n);
    const int64_t half = static_cast<int64_t>(n) * r;
    Wide *second = in + half;
    ct::BlasConnector::trsm('R', 'U', 'C', 'N', n, r, one, v, r, second, n);
    for (int64_t i = 0; i < half; ++i)
    {
        in[i] += second[i];
        second[i] *= minus_i * alpha;
    }
}
} // namespace

template <typename T, typename Device>
void PTSpace<T, Device>::set_groups(
    const OrbLayout &layout,
    const pt::Groups &groups,
    Wide coeff,
    Projection projection)
{
    layout_ = layout;
    coeff_ = coeff;
    projection_ = projection;
    rank_ = 0;
    starts_.resize(groups.size());
    counts_.resize(groups.size());
    group_idx_.resize(layout.bands);
    int first = 0;
    for (size_t g = 0; g < groups.size(); ++g)
    {
        std::fill_n(group_idx_.begin() + first, groups[g].size(), g);
        first += groups[g].size();
    }
}

template <typename T, typename Device>
void PTSpace<T, Device>::prepare_subspace(
    LinearAlgebra<T, Device> &algebra,
    const OrbLayout &layout,
    const pt::Groups &groups,
    const T *psi,
    const T *hpsi,
    const ct::Tensor &energy,
    Wide coeff)
{
    set_groups(layout, groups, coeff, Projection::galerkin);
    const int bands = layout_.bands;
    const int ld = layout_.ld;
    const int dim = orb_dim(layout_);
    const ct::Tensor overlap = algebra.gram_tensor(ld, dim, bands, psi);
    const int64_t elements = static_cast<int64_t>(bands) * bands;
    ct::reserve_buffer<Wide, CPU>(&transform_, elements);
    ct::reserve_buffer<double, CPU>(&mu_, bands);
    transform_.zero();
    const Wide one(1);
    const Wide zero(0);
    for (size_t g = 0; g < groups.size(); ++g)
    {
        const std::vector<int> &group = groups[g];
        const int n = group.size();
        ct::Tensor b = pt::group_block(overlap, bands, group);
        const ct::Tensor k = pt::group_block(energy, bands, group);
        const int count = orth_basis(&b, n, 0.0, comm_);
        if (count == 0)
        {
            ModuleBase::WARNING_QUIT("PT-CN", "Empty orbital subspace.");
        }
        // B^H S B = I. The spectrum of B^H K B only enters the Galerkin solve.
        ct::Tensor kb(ct::DataType::DT_COMPLEX_DOUBLE, {n, count});
        ct::Tensor projected(ct::DataType::DT_COMPLEX_DOUBLE, {count, count});
        Wide *tmp = kb.data<Wide>();
        Wide *small = projected.data<Wide>();
        const Wide *basis = b.data<Wide>();
        ModuleBase::gemm_op<Wide, CPU>()('N', 'N', n, count, n, &one, k.data<Wide>(), n, basis, n, &zero, tmp, n);
        ModuleBase::gemm_op<Wide, CPU>()('C', 'N', count, count, n, &one, basis, n, tmp, n, &zero, small, count);
        double *mu = mu_.data<double>() + rank_;
        pt::eigensystem(count, comm_, &projected, mu);
        ModuleBase::gemm_op<Wide, CPU>()('N', 'N', n, count, count, &one, basis, n, small, count, &zero, tmp, n);
        Wide *columns = transform_.data<Wide>() + rank_ * bands;
        embed_group(tmp, group, count, bands, columns);
        starts_[g] = rank_;
        counts_[g] = count;
        rank_ += count;
    }
    const int64_t size = static_cast<int64_t>(ld) * rank_;
    const int64_t storage = 2 * size;
    ct::reserve_buffer<T, Device>(&basis_, storage);
    T *q = basis_.data<T>();
    T *hq = q + size;
    const int64_t count = static_cast<int64_t>(bands) * rank_;
    const T *c = algebra.prepare_coefficients(transform_.data<Wide>(), count);
    algebra.expand_prepared(ld, dim, bands, rank_, psi, c, q, T(0));
    algebra.expand_prepared(ld, dim, bands, rank_, hpsi, c, hq, T(0));
}

template <typename T, typename Device>
void PTSpace<T, Device>::save_changes(
    LinearAlgebra<T, Device> &algebra,
    const pt::Groups &groups,
    const T *solution,
    const T *seed,
    PTDirections *history)
{
    const int ld = layout_.ld;
    const int dim = orb_dim(layout_);
    const int bands = layout_.bands;
    const int64_t size = static_cast<int64_t>(ld) * bands;
    ct::reserve_buffer<T, Device>(&delta_, size);
    T *delta = delta_.data<T>();
    linear_op<T, Device>().batch(ld, dim, bands, delta, solution, seed, T(1), T(-1), nullptr, nullptr, nullptr);
    const ct::Tensor gram = algebra.gram_tensor(ld, dim, bands, delta);
    const double eps = std::numeric_limits<typename T::value_type>::epsilon();
    // Bound the subtraction noise from both operands using ||solution|| <= ||seed|| + ||delta||.
    const ct::Tensor norms = algebra.dots_tensor(ld, dim, bands, 1, 0, seed, seed);
    const Wide *seed_norms = norms.data<Wide>();
    const Wide *overlap = gram.data<Wide>();
    const int64_t elements = static_cast<int64_t>(bands) * bands;
    ct::reserve_buffer<Wide, CPU>(&transform_, elements);
    transform_.zero();
    int first = 0;
    int directions = 0;
    history->ranks.clear();
    std::vector<int> packed;
    for (const std::vector<int> &group : groups)
    {
        const int n = group.size();
        // Both seed and solution already use packed, rotated order.
        packed.resize(n);
        std::iota(packed.begin(), packed.end(), first);
        ct::Tensor block = pt::group_block(gram, bands, packed);
        double seed_sq = 0.0;
        double delta_sq = 0.0;
        for (const int j : packed)
        {
            seed_sq += seed_norms[j].real();
            delta_sq += overlap[j + j * bands].real();
        }
        const double cutoff = eps * (2.0 * std::sqrt(seed_sq) + std::sqrt(delta_sq));
        const int count = orth_basis(&block, n, cutoff, comm_);
        history->ranks.push_back(count);
        Wide *columns = transform_.data<Wide>() + directions * bands;
        embed_group(block.data<Wide>(), packed, count, bands, columns);
        directions += count;
        first += n;
    }
    if (directions > 0)
    {
        const int64_t count = static_cast<int64_t>(bands) * directions;
        const T *c = algebra.prepare_coefficients(transform_.data<Wide>(), count);
        const int64_t length = static_cast<int64_t>(ld) * directions;
        ct::reserve_buffer<T, Device>(&history->z, length);
        T *z = history->z.data<T>();
        algebra.expand_prepared(ld, dim, bands, directions, delta, c, z, T(0));
    }
}

template <typename T, typename Device>
void PTSpace<T, Device>::center_images(
    LinearAlgebra<T, Device> &algebra,
    const pt::Groups &groups,
    const double *shifts,
    const T *z,
    T *hz)
{
    // Remove the common energy offset before forming the Gram matrix, preserving HZ - lambda Z.
    double *relative = relative_.resize(layout_.bands);
    ct::reserve_buffer<Wide, CPU>(&transform_, rank_);
    Wide *centers = transform_.data<Wide>();
    int first = 0;
    for (size_t g = 0; g < groups.size(); ++g)
    {
        const int n = groups[g].size();
        const double center = std::accumulate(shifts + first, shifts + first + n, 0.0) / n;
        std::fill_n(centers + starts_[g], counts_[g], center);
        for (int j = first; j < first + n; ++j)
        {
            relative[j] = shifts[j] - center;
        }
        first += n;
    }
    relative_.upload();
    const T *c = algebra.prepare_coefficients(centers, rank_);
    linear_op<T, Device>().batch(layout_.ld, orb_dim(layout_), rank_, hz, hz, z, T(1), T(-1), nullptr, c, nullptr);
}

template <typename T, typename Device>
void PTSpace<T, Device>::ShiftedSchur::factor(
    int rank,
    const ct::Tensor &gram,
    double alpha,
    const diag_comm_info &comm)
{
    rank_ = rank;
    const int n = 2 * rank;
    const int64_t square = static_cast<int64_t>(n) * n;
    const int64_t size = 2 * square + square / 2;
    ct::reserve_buffer<Wide, CPU>(&factors_, size);
    Wide *t = factors_.data<Wide>();
    if (comm.rank == 0)
    {
        ct::Tensor u(ct::DataType::DT_COMPLEX_DOUBLE, {rank, rank});
        ct::Tensor v(ct::DataType::DT_COMPLEX_DOUBLE, {rank, rank});
        ct::Tensor q(ct::DataType::DT_COMPLEX_DOUBLE, {n, n});
        linearize(rank, gram.data<Wide>(), alpha, u.data<Wide>(), v.data<Wide>(), t);
        schur(n, t, q.data<Wide>());
        Wide *in = t + square;
        Wide *out = in + square;
        projections(rank, q.data<Wide>(), u.data<Wide>(), v.data<Wide>(), alpha, in, out);
    }
#ifdef __MPI
    if (comm.nproc > 1)
    {
        Parallel_Common::bcast_data(t, size, comm.comm, 0);
    }
#endif
}

template <typename T, typename Device>
void PTSpace<T, Device>::ShiftedSchur::solve(
    int cols,
    const double *shifts,
    const Wide *dots,
    Wide *eta) const
{
    const int n = 2 * rank_;
    const int64_t square = static_cast<int64_t>(n) * n;
    const Wide *t = factors_.data<Wide>();
    const Wide *in = t + square;
    const Wide *out = in + square;
    const int64_t size = square + static_cast<int64_t>(n) * cols;
    ct::reserve_buffer<Wide, CPU>(&work_, size);
    Wide *shifted = work_.data<Wide>();
    Wide *rhs = shifted + square;
    const Wide one(1);
    const Wide zero(0);
    ModuleBase::gemm_op<Wide, CPU>()('N', 'N', n, cols, n, &one, in, n, dots, n, &zero, rhs, n);
    std::copy_n(t, square, shifted);
    for (int j = 0; j < cols; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const int k = i + i * n;
            shifted[k] = t[k] - shifts[j];
        }
        Wide *column = rhs + j * n;
        ct::BlasConnector::trsm('L', 'U', 'N', 'N', n, 1, one, shifted, n, column, n);
    }
    ModuleBase::gemm_op<Wide, CPU>()('N', 'N', rank_, cols, n, &one, out, rank_, rhs, n, &zero, eta, rank_);
}

template <typename T, typename Device>
void PTSpace<T, Device>::prepare_recycle(
    LinearAlgebra<T, Device> &algebra,
    const OrbLayout &layout,
    const pt::Groups &groups,
    const HSOperator<T, Device> &op,
    const PTDirections &history,
    const PTShifts<Device> &shifts,
    Wide coeff)
{
    set_groups(layout, groups, coeff, Projection::least_squares);
    for (size_t g = 0; g < history.ranks.size(); ++g)
    {
        starts_[g] = rank_;
        counts_[g] = history.ranks[g];
        rank_ += counts_[g];
    }
    if (rank_ == 0)
    {
        return;
    }
    const int ld = layout_.ld;
    const int twice = 2 * rank_;
    const int64_t size = static_cast<int64_t>(ld) * rank_;
    ct::reserve_buffer<T, Device>(&basis_, 2 * size);
    T *z = basis_.data<T>();
    T *hz = z + size;
    const int dim = orb_dim(layout_);
    if (dim > 0)
    {
        base_device::memory::synchronize_memory_2d_op<T, Device, Device>()(z, ld, history.z.data<T>(), ld, dim, rank_);
    }
    const OrbLayout directions{ld, layout_.npw, layout_.npol, rank_};
    zero_pad<T, Device>(z, directions);
    op.hpsi(z, hz, ld, rank_);
    zero_pad<T, Device>(hz, directions);
    const double *values = shifts.host();
    center_images(algebra, groups, values, z, hz);
    const ct::Tensor gram = algebra.gram_tensor(ld, dim, twice, z);
    schur_.resize(groups.size());
    active_cols_.resize(groups.size());
    std::vector<int> indices;
    for (size_t g = 0; g < groups.size(); ++g)
    {
        const int count = counts_[g];
        const int start = starts_[g];
        if (count > 0)
        {
            const int width = 2 * count;
            indices.resize(width);
            std::iota(indices.begin(), indices.begin() + count, start);
            std::iota(indices.begin() + count, indices.end(), start + rank_);
            const ct::Tensor block = pt::group_block(gram, twice, indices);
            const double alpha = coeff.imag();
            schur_[g].factor(count, block, alpha, comm_);
        }
    }
}

template <typename T, typename Device>
void PTSpace<T, Device>::recycle_weights(
    const double *shifts,
    int nvec,
    const int *initial_col_idx,
    const T *dots,
    Wide *weights) const
{
    // A Krylov column exchange can interleave groups. Gather by occupation before the two dense products.
    for (std::vector<int> &cols : active_cols_)
    {
        cols.clear();
    }
    for (int j = 0; j < nvec; ++j)
    {
        const int a = initial_col_idx ? initial_col_idx[j] : j;
        active_cols_[group_idx_[a]].push_back(j);
    }
    for (size_t g = 0; g < active_cols_.size(); ++g)
    {
        const int count = active_cols_[g].size();
        const int r = counts_[g];
        if (count == 0 || r == 0)
        {
            continue;
        }
        const int64_t size = static_cast<int64_t>(r) * count;
        const int64_t length = 3 * size;
        ct::reserve_buffer<Wide, CPU>(&packed_, length);
        ct::reserve_buffer<double, CPU>(&scaled_shifts_, count);
        Wide *in = packed_.data<Wide>();
        Wide *out = in + 2 * size;
        double *scaled = scaled_shifts_.data<double>();
        for (int k = 0; k < count; ++k)
        {
            const int j = active_cols_[g][k];
            const int a = initial_col_idx ? initial_col_idx[j] : j;
            scaled[k] = coeff_.imag() * shifts[a];
            const T *src = dots + starts_[g] + 2 * rank_ * j;
            Wide *dst = in + 2 * r * k;
            std::copy_n(src, r, dst);
            std::copy_n(src + rank_, r, dst + r);
        }
        schur_[g].solve(count, scaled, in, out);
        for (int k = 0; k < count; ++k)
        {
            const int j = active_cols_[g][k];
            std::copy_n(out + r * k, r, weights + starts_[g] + rank_ * j);
        }
    }
}

template <typename T, typename Device>
const T *PTSpace<T, Device>::weights(
    LinearAlgebra<T, Device> &algebra,
    const double *shifts,
    const T *v,
    int nvec,
    const int *initial_col_idx) const
{
    const bool recycle = projection_ == Projection::least_squares;
    const int rows = recycle ? 2 * rank_ : rank_;
    const int64_t size = static_cast<int64_t>(rows) * nvec;
    const int64_t elements = static_cast<int64_t>(rank_) * nvec;
    ct::reserve_buffer<T, CPU>(&dots_, size);
    ct::reserve_buffer<Wide, CPU>(&weights_, elements);
    T *dots = dots_.data<T>();
    Wide *c = weights_.data<Wide>();
    std::fill_n(c, elements, Wide(0));
    // High-dimensional projection and reduction use T. Solve for the small coefficients in FP64.
    algebra.project_into(layout_.ld, orb_dim(layout_), rows, nvec, basis_.data<T>(), v, dots);
    if (recycle)
    {
        recycle_weights(shifts, nvec, initial_col_idx, dots, c);
    }
    else
    {
        const double *mu = mu_.data<double>();
        for (int j = 0; j < nvec; ++j)
        {
            const int a = initial_col_idx ? initial_col_idx[j] : j;
            const int g = group_idx_[a];
            for (int l = 0; l < counts_[g]; ++l)
            {
                const int i = starts_[g] + l;
                const int k = i + j * rank_;
                c[k] = Wide(dots[k]) / (1.0 + coeff_ * (mu[i] - shifts[a]));
            }
        }
    }
    return algebra.prepare_coefficients(c, elements);
}

template <typename T, typename Device>
void PTSpace<T, Device>::project(
    LinearAlgebra<T, Device> &algebra,
    const PTShifts<Device> &spectrum,
    const T *v,
    int nvec,
    const int *initial_col_idx,
    T *u,
    T *residual) const
{
    const int ld = layout_.ld;
    const int dim = orb_dim(layout_);
    const PTShifts<Device> &energies = projection_ == Projection::least_squares ? relative_ : spectrum;
    const double *values = energies.host();
    const T *c = weights(algebra, values, v, nvec, initial_col_idx);
    const T *z = basis_.data<T>();
    const T *hz = z + static_cast<int64_t>(ld) * rank_;
    algebra.expand_prepared(ld, dim, rank_, nvec, z, c, u, T(0));
    algebra.expand_prepared(ld, dim, rank_, nvec, hz, c, residual, T(0));
    const int *cols = spectrum.indices(initial_col_idx, nvec);
    const double *shifts = energies.device();
    const T coeff = static_cast<T>(coeff_);
    pt_op<T, Device>().shifted(ld, dim, nvec, cols, shifts, coeff, u, v, residual);
}

template <typename T, typename Device>
PTPrecond<T, Device>::PTPrecond(
    LinearAlgebra<T, Device> &algebra,
    const double *kinetic,
    int dim,
    const PTShifts<Device> &shifts,
    T coeff,
    const PTSpace<T, Device> *space,
    T *residual)
    : algebra_(algebra), kinetic_(kinetic), dim_(dim), shifts_(shifts), coeff_(coeff), space_(space),
      residual_(residual)
{
}

template <typename T, typename Device>
void PTPrecond<T, Device>::apply(
    const T *x,
    T *y,
    int ld,
    int nvec,
    const int *initial_col_idx) const
{
    if (is_identity())
    {
        if (dim_ > 0)
        {
            base_device::memory::synchronize_memory_2d_op<T, Device, Device>()(y, ld, x, ld, dim_, nvec);
        }
        return;
    }
    const T *v = x;
    const T *u = nullptr;
    if (space_)
    {
        space_->project(algebra_, shifts_, x, nvec, initial_col_idx, y, residual_);
        v = residual_;
        u = y;
    }
    const int *cols = shifts_.indices(initial_col_idx, nvec);
    const double *shifts = shifts_.device();
    pt_op<T, Device>().kinetic(ld, dim_, nvec, cols, shifts, coeff_, kinetic_, v, u, y);
}

template class PTSpace<std::complex<float>, base_device::DEVICE_CPU>;
template class PTPrecond<std::complex<float>, base_device::DEVICE_CPU>;
template class PTSpace<std::complex<double>, base_device::DEVICE_CPU>;
template class PTPrecond<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class PTSpace<std::complex<float>, base_device::DEVICE_GPU>;
template class PTPrecond<std::complex<float>, base_device::DEVICE_GPU>;
template class PTSpace<std::complex<double>, base_device::DEVICE_GPU>;
template class PTPrecond<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
