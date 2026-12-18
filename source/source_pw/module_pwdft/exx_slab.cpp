#include "source_pw/module_pwdft/exx_slab.h"

#ifdef __MPI
#include "source_base/module_device/memory_op.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <limits>
#include <type_traits>

namespace hamilt
{
namespace exx_grid
{
template <typename T, typename Device>
SlabExchange<T, Device>::SlabExchange(const ModulePW::PW_Basis &basis, const Parallel_Kpoints &pools)
    : basis_(basis), my_pool_(pools.my_pool)
{
    const std::size_t send_size = static_cast<std::size_t>(basis.nrxx) * (pools.kpar - 1);
    const std::size_t max_displ = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (send_size > max_displ)
    {
        ModuleBase::WARNING_QUIT(
            "SlabExchange",
            "EXX transfer between unequal k-point pools exceeds the MPI_Alltoallv integer displacement limit");
    }
    const int nproc = pools.nproc;
    const int rank = pools.get_startpro_pool(pools.my_pool) + basis.poolrank;
    std::vector<int> starts(nproc, 0);
    std::vector<int> sizes(nproc, 0);
    // For unequal MPI k-point pools, collect each rank's actual z range to determine where orbital data belong.
    starts[rank] = basis.startz_current;
    sizes[rank] = basis.nplane;
    Parallel_Reduce::reduce_all(starts.data(), nproc);
    Parallel_Reduce::reduce_all(sizes.data(), nproc);
    z_offset_.resize(nproc);
    z_count_.resize(nproc);
    zeros_.resize(nproc);
    counts_.assign(pools.kpar, zeros_);
    displs_.assign(pools.kpar, zeros_);
    // Each remote peer receives our overlap when we own the source, and sends it in the opposite direction.
    int sent = 0;
    for (int pool = 0; pool < pools.kpar; ++pool)
    {
        if (pool == my_pool_)
        {
            continue;
        }
        const int first = pools.get_startpro_pool(pool);
        const int limit = pool + 1 < pools.kpar ? pools.get_startpro_pool(pool + 1) : nproc;
        int received = 0;
        for (int peer = first; peer < limit; ++peer)
        {
            const int begin = std::max(basis.startz_current, starts[peer]);
            const int end = std::min(basis.startz_current + basis.nplane, starts[peer] + sizes[peer]);
            z_offset_[peer] = begin - basis.startz_current;
            z_count_[peer] = std::max(0, end - begin);
            const int count = basis.nxy * z_count_[peer];
            counts_[my_pool_][peer] = count;
            counts_[pool][peer] = count;
            displs_[my_pool_][peer] = sent;
            displs_[pool][peer] = received;
            sent += count;
            received += count;
        }
    }
    if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        local_.resize(basis.nrxx);
    }
    // Size the unequal-pool transfer buffer for one copy of the local slab per receiving k-point pool.
    send_.resize(send_size);
    recv_.resize(basis.nrxx);
}

template <typename T, typename Device>
void SlabExchange<T, Device>::transfer(const int source_pool, T *slab)
{
    const bool sending = source_pool == my_pool_;
    const std::vector<int> &counts = counts_[source_pool];
    const std::vector<int> &displs = displs_[source_pool];
    T *local = slab;
    if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        local = local_.data();
        if (sending)
        {
            base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, Device>()(local, slab, basis_.nrxx);
        }
    }
    if (sending)
    {
        for (std::size_t peer = 0; peer < counts.size(); ++peer)
        {
            if (counts[peer] == 0)
            {
                continue;
            }
            for (int xy = 0; xy < basis_.nxy; ++xy)
            {
                const T *from = local + xy * basis_.nplane + z_offset_[peer];
                T *to = send_.data() + displs[peer] + xy * z_count_[peer];
                std::copy_n(from, z_count_[peer], to);
            }
        }
    }
    const int *send_counts = sending ? counts.data() : zeros_.data();
    const int *recv_counts = sending ? zeros_.data() : counts.data();
    Parallel_Common::alltoallv_data(
        send_.data(), send_counts, displs.data(), recv_.data(), recv_counts, displs.data(), MPI_COMM_WORLD);
    if (!sending)
    {
        for (std::size_t peer = 0; peer < counts.size(); ++peer)
        {
            if (counts[peer] == 0)
            {
                continue;
            }
            for (int xy = 0; xy < basis_.nxy; ++xy)
            {
                const T *from = recv_.data() + displs[peer] + xy * z_count_[peer];
                T *to = local + xy * basis_.nplane + z_offset_[peer];
                std::copy_n(from, z_count_[peer], to);
            }
        }
        if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>()(slab, local, basis_.nrxx);
        }
    }
}

template class SlabExchange<std::complex<float>, base_device::DEVICE_CPU>;
template class SlabExchange<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class SlabExchange<std::complex<float>, base_device::DEVICE_GPU>;
template class SlabExchange<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace exx_grid
} // namespace hamilt
#endif // __MPI
