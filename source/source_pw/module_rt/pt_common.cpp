#include "source_pw/module_rt/pt_common.h"

#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#include "source_base/parallel_device.h"

#include <algorithm>
#include <map>
#include <type_traits>

namespace hsolver
{
namespace pt
{
using Wide = std::complex<double>;

Groups group_bands(const ModuleBase::matrix &weights, int ik)
{
    // Pack groups in order of first occurrence and retain the original band numbers.
    Groups groups;
    std::map<double, int> index;
    for (int i = 0; i < weights.nc; ++i)
    {
        const int next = groups.size();
        const double occupation = weights(ik, i);
        const std::pair<std::map<double, int>::iterator, bool> entry = index.emplace(occupation, next);
        if (entry.second)
        {
            groups.emplace_back();
        }
        groups[entry.first->second].push_back(i);
    }
    return groups;
}

ct::Tensor group_block(const ct::Tensor &matrix, int ld, const std::vector<int> &group)
{
    const int n = group.size();
    ct::Tensor block(ct::DataType::DT_COMPLEX_DOUBLE, {n, n});
    const Wide *src = matrix.data<Wide>();
    Wide *dst = block.data<Wide>();
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            const Wide ij = src[group[i] + ld * group[j]];
            const Wide ji = src[group[j] + ld * group[i]];
            dst[i + j * n] = 0.5 * (ij + std::conj(ji));
        }
    }
    return block;
}

void eigensystem(
    int n,
    const diag_comm_info &comm,
    ct::Tensor *block,
    double *values)
{
    Wide *vectors = block->data<Wide>();
    if (comm.rank == 0)
    {
        ct::kernels::lapack_heevd<Wide, ct::DEVICE_CPU> solve;
        solve(n, vectors, n, values);
    }
#ifdef __MPI
    if (comm.nproc > 1)
    {
        const int elements = n * n;
        Parallel_Common::bcast_data(values, n, comm.comm, 0);
        Parallel_Common::bcast_data(vectors, elements, comm.comm, 0);
    }
#endif
}
} // namespace pt

template <typename T, typename Device>
void pt_project(
    LinearAlgebra<T, Device> &algebra,
    const OrbLayout &layout,
    const pt::Groups &groups,
    const ct::Tensor &energy,
    const T *psi,
    T *hpsi)
{
    const int bands = layout.bands;
    ct::Tensor projection(ct::DataType::DT_COMPLEX_DOUBLE, {bands, bands});
    projection.zero();
    const pt::Wide *e = energy.data<pt::Wide>();
    pt::Wide *data = projection.data<pt::Wide>();
    for (const std::vector<int> &group : groups)
    {
        for (const int j : group)
        {
            for (const int i : group)
            {
                data[i + j * bands] = -e[i + j * bands];
            }
        }
    }
    const int64_t elements = projection.NumElements();
    const T *c = algebra.prepare_coefficients(data, elements);
    algebra.expand_prepared(layout.ld, orb_dim(layout), bands, bands, psi, c, hpsi, T(1));
}

template <typename Device>
double *PTShifts<Device>::resize(int bands)
{
    bands_ = bands;
    ct::reserve_buffer<double, base_device::DEVICE_CPU>(&values_, bands_);
    return values_.data<double>();
}

template <typename Device>
void PTShifts<Device>::upload()
{
    if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        ct::reserve_buffer<double, Device>(&device_values_, bands_);
        base_device::memory::synchronize_memory_op<double, Device, base_device::DEVICE_CPU>()(
            device_values_.data<double>(), host(), bands_);
    }
}

template <typename Device>
const double *PTShifts<Device>::device() const
{
    return std::is_same<Device, base_device::DEVICE_CPU>::value ? host() : device_values_.data<double>();
}

template <typename Device>
const int *PTShifts<Device>::indices(const int *initial_col_idx, int cols) const
{
    if (std::is_same<Device, base_device::DEVICE_CPU>::value || initial_col_idx == nullptr)
    {
        return initial_col_idx;
    }
    if (copied_cols_.size() < static_cast<size_t>(cols) ||
        !std::equal(initial_col_idx, initial_col_idx + cols, copied_cols_.begin()))
    {
        copied_cols_.assign(initial_col_idx, initial_col_idx + cols);
        ct::reserve_buffer<int, Device>(&device_cols_, bands_);
        base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>()(
            device_cols_.data<int>(), initial_col_idx, cols);
    }
    return device_cols_.data<int>();
}

template class PTShifts<base_device::DEVICE_CPU>;
template void pt_project(
    LinearAlgebra<std::complex<float>, base_device::DEVICE_CPU> &,
    const OrbLayout &,
    const pt::Groups &,
    const ct::Tensor &,
    const std::complex<float> *,
    std::complex<float> *);
template void pt_project(
    LinearAlgebra<std::complex<double>, base_device::DEVICE_CPU> &,
    const OrbLayout &,
    const pt::Groups &,
    const ct::Tensor &,
    const std::complex<double> *,
    std::complex<double> *);
#if defined(__CUDA) || defined(__ROCM)
template class PTShifts<base_device::DEVICE_GPU>;
template void pt_project(
    LinearAlgebra<std::complex<float>, base_device::DEVICE_GPU> &,
    const OrbLayout &,
    const pt::Groups &,
    const ct::Tensor &,
    const std::complex<float> *,
    std::complex<float> *);
template void pt_project(
    LinearAlgebra<std::complex<double>, base_device::DEVICE_GPU> &,
    const OrbLayout &,
    const pt::Groups &,
    const ct::Tensor &,
    const std::complex<double> *,
    std::complex<double> *);
#endif
} // namespace hsolver
