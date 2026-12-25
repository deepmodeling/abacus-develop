#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_cell/parallel_kpoints.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace hamilt
{
namespace
{
// All pools know the same occupation table, so this schedule needs no collective.
void target_pools(
    const Parallel_Kpoints &pools,
    const std::vector<std::vector<int>> &bands,
    const int round,
    std::vector<int> *receivers)
{
    receivers->clear();
    for (int pool = 0; pool < pools.kpar; ++pool)
    {
        if (round < pools.nks_pool[pool] && !bands[pools.startk_pool[pool] + round].empty())
        {
            receivers->push_back(pool);
        }
    }
}

ModuleBase::matrix reduce_stress(double *sum)
{
    Parallel_Reduce::reduce_all(sum, 6);
    ModuleBase::matrix sigma(3, 3);
    int index = 0;
    for (int a = 0; a < 3; ++a)
    {
        for (int b = a; b < 3; ++b)
        {
            sigma(a, b) = sigma(b, a) = sum[index];
            ++index;
        }
    }
    return sigma;
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_pair_rho2(
    const int count,
    const double *weights,
    const T *orbital,
    const double source_weight,
    double *rho2) const
{
    const int npw = rhopw_dev_->npw;
    const int grid = exx_grid_size();
    const int chunk = exx_band_chunk(count);
    const bool local = exx_grid_active();
    const int stride = local ? grid : npw;
    const int *map = local ? active_map_rho() : nullptr;
    for (int start = 0; start < count; start += chunk)
    {
        const int remaining = count - start;
        const int size = std::min(chunk, remaining);
        const T *rho = pair_densities(start, size, 0, orbital, grid);
        const double *batch_wg = weights + start;
        exx_cal_energy_op<Real, Device>().add_batch_rho2(size, npw, stride, map, rho, batch_wg, source_weight, rho2);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::cal_kq_rho2(
    const int ik,
    const int local_q,
    const int send_pool,
    const T *psi_q,
    const int width,
    const std::vector<int> &bands,
    const double *source_wg,
    const double source_scale,
    const ExxQPoint *qpoint,
    const int count,
    const double *target_wg,
    double *rho2) const
{
    const int grid = exx_grid_size();
    const bool is_identity = (qpoint == nullptr || qpoint->identity);
    const bool cached = local_q >= 0 && local_q == ik && is_identity;
    const bool needs_rot = qpoint != nullptr && !qpoint->identity && !qpoint->conjugate_only;
    if (needs_rot)
    {
        psi_rot_real_.resize({grid});
    }
    for (std::size_t j = 0; j < bands.size(); ++j)
    {
        const int jb = bands[j];
        T *orbital = needs_rot ? psi_rot_real_.data<T>() : psi_mq_real;
        if (cached)
        {
            orbital = targets_.data<T>() + j * grid;
        }
        else if (local_q >= 0)
        {
            const T *source = psi_q + static_cast<std::size_t>(jb) * width;
            if (qpoint != nullptr) { orbital = prepare_source_orbital(*qpoint, local_q, source); }
            else { wfc_to_real_exx(source, local_q); }
        }
#ifdef __MPI
        if (send_pool >= 0)
        {
            transfer_source(send_pool, orbital, grid);
        }
#endif
        if (count > 0)
        {
            add_pair_rho2(count, target_wg, orbital, source_wg[jb] * source_scale, rho2);
        }
    }
}

template <typename T, typename Device>
ModuleBase::matrix OperatorEXXPW<T, Device>::cal_exx_stress(
    const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg) const
{
    ModuleBase::timer::start("OperatorEXXPW", "cal_exx_stress");
    using Cpu = base_device::DEVICE_CPU;
    using Copy = base_device::memory::synchronize_memory_op<double, Device, Cpu>;
    maybe_setup_exx_grid();
    const int npw = rhopw_dev_->npw;
    const int grid = exx_grid_size();
    const bool local = exx_grid_active();
    // Pair densities already include 1/Omega. Local batch FFTs also need 1/N per amplitude.
    const double norm = local ? 1.0 / grid / grid : 1.0;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const double scale = -0.5 * hybrid_alpha_ * ModuleBase::FOUR_PI * ModuleBase::e2 * norm / spin_deg;
    const double one = 1.0;

    const K_Vectors &kv = *source_points_;
    const Parallel_Kpoints &pools = kv.para_k;
    const bool multi = pools.kpar > 1;
    const int nk = wfcpw->nks / kv.get_spin_mult();
    const int nq_ibz = multi ? (kv.get_nkstot() / kv.get_spin_mult()) : nk;
    const int nq_loop = has_reduced_q_ ? static_cast<int>(full_q_.size()) : nq_ibz;
    const int first = multi ? pools.startk_pool[pools.my_pool] : 0;
    const int rounds = multi ? pools.get_max_nks_pool() : nk;
    const int nbands = psi.get_nbands();
    const int width = psi.get_nbasis();
    const T *orbitals = psi.get_pointer() - psi.get_psi_bias();
    const std::size_t k_stride = static_cast<std::size_t>(nbands) * width;
    const std::vector<ModuleBase::Vector3<double>> &qc = multi ? qvec_c_ : kv.kvec_c;
    const std::vector<ModuleBase::Vector3<double>> &qd = multi ? qvec_d_ : kv.kvec_d;

    ct::Tensor stress(ct::DataType::DT_DOUBLE, device_, {6});
    stress.zero();
    ct::Tensor kernel(ct::DataType::DT_DOUBLE, device_, {6, npw});
    double *stress_dev = stress.data<double>();
    double *kernel_dev = kernel.data<double>();
    const bool gpu = device_ == ct::DeviceType::GpuDevice;
    const std::size_t kernel_size = gpu ? kernel.NumElements() : 0;
    std::vector<double> host_kernel(kernel_size);
    double *host = gpu ? host_kernel.data() : kernel_dev;
    std::vector<Tensor> stress_q0_cache(nk);
    std::vector<bool> q0_ready(nk, false);
    ct::Tensor rho2(ct::DataType::DT_DOUBLE, device_, {npw});
    ct::Tensor weights(ct::DataType::DT_DOUBLE, device_, {nbands});
    double *rho2_dev = rho2.data<double>();
    double *weights_dev = weights.data<double>();
    const int host_nbands = gpu ? nbands : 0;
    std::vector<double> occupied(host_nbands);
    double *target_wg = gpu ? occupied.data() : weights_dev;
    ModuleBase::matrix global_wg;
    std::vector<std::vector<int>> bands;
    std::vector<int> receivers;
    if (multi)
    {
        receivers.reserve(pools.kpar);
    }
    for (int spin = 0; spin < kv.get_spin_mult(); ++spin)
    {
        // Both sides of the stress use the current SCF state, including when ACE is active.
        if (!gather_bands(spin, wg, &global_wg, &bands))
        {
            continue;
        }
        const int offset = spin * nk;
        const ModuleBase::matrix &source_wg = multi ? global_wg : wg;
        for (int round = 0; round < rounds; ++round)
        {
            if (multi)
            {
                target_pools(pools, bands, round, &receivers);
                if (receivers.empty())
                {
                    continue;
                }
            }
            const int count = round < nk ? static_cast<int>(bands[first + round].size()) : 0;
            const int ik = count > 0 ? offset + round : -1;
            if (count > 0)
            {
                const std::vector<int> &active = bands[first + round];
                const T *psi_k = orbitals + ik * k_stride;
                const T *target = active_targets(psi_k, width, active);
                cache_targets(ik, count, width, target);
                for (int i = 0; i < count; ++i)
                {
                    target_wg[i] = wg(ik, active[i]);
                }
                if (gpu)
                {
                    Copy()(weights_dev, target_wg, count);
                }
            }
            else if (!multi)
            {
                continue;
            }
            // Idle pools participate whenever another pool needs a remote source.
            for (int idx = 0; idx < nq_loop; ++idx)
            {
                const ExxQPoint *qp = has_reduced_q_ ? &full_q_[idx] : nullptr;
                const int rep = has_reduced_q_ ? qp->rep_global : idx;
                if (bands[rep].empty())
                {
                    continue;
                }
                const int owner = has_reduced_q_ ? qp->rep_pool : (multi ? pools.whichpool[rep] : 0);
                const bool owns_q = !multi || owner == pools.my_pool;
                const int local_q = owns_q ? (offset + (has_reduced_q_ ? qp->rep_local : (rep - first))) : -1;
                const bool transfer = multi && (receivers.size() > 1 || receivers.front() != owner);
                if (count == 0 && !transfer)
                {
                    continue;
                }
                if (count > 0)
                {
                    rho2.zero();
                }
                const T *psi_q = owns_q ? orbitals + local_q * k_stride : nullptr;
                const int wg_idx = multi ? rep : local_q;
                const double *wg_q = &source_wg(wg_idx, 0);
                const double wscale = has_reduced_q_ ? qp->weight_scale : 1.0;
                const int send_pool = transfer ? owner : -1;
                cal_kq_rho2(
                    ik, local_q, send_pool, psi_q, width, bands[rep], wg_q, wscale, qp, count, weights_dev, rho2_dev);
                if (count == 0)
                {
                    continue;
                }

                // Overlap the shared zero-mode sum with the first pair density on the GPU.
                if (!q0_ready[round])
                {
                    stress_q0_cache[round] = stress_q0(round);
                    q0_ready[round] = true;
                }
                const ModuleBase::Vector3<double> &qc_i = has_reduced_q_ ? qp->qvec_c : qc[rep];
                const ModuleBase::Vector3<double> &qd_i = has_reduced_q_ ? qp->qvec_d : qd[rep];
                stress_kernel(ik, qc_i, qd_i, stress_q0_cache[round], host);
                if (gpu)
                {
                    Copy()(kernel_dev, host, kernel_size);
                }
                ModuleBase::gemv_op<double, Device>()(
                    'T', npw, 6, &scale, kernel_dev, npw, rho2_dev, 1, &one, stress_dev, 1);
            }
        }
    }
    Tensor sum = {};
    base_device::memory::synchronize_memory_op<double, Cpu, Device>()(sum.data(), stress_dev, 6);
    ModuleBase::matrix sigma = reduce_stress(sum.data());
    symmetrize_exx_stress(&sigma);
    ModuleBase::timer::end("OperatorEXXPW", "cal_exx_stress");
    return sigma;
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
