#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace hamilt
{
template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_pair_spectrum(
    const int count,
    const double *weights,
    const T *orbital,
    const double source_weight,
    double *spectrum) const
{
    const int npw = rhopw_dev_->npw;
    const int grid = exx_grid_size();
    const int chunk = exx_band_chunk(count);
    const bool local = exx_grid_active();
    const int stride = local ? grid : npw;
    const int *map = local ? active_map_rho() : nullptr;
    for (int start = 0; start < count; start += chunk)
    {
        const int size = std::min(chunk, count - start);
        const T *rho = pair_densities(start, size, 0, orbital, grid);
        exx_cal_energy_op<Real, Device>().add_pair_norms(
            size, npw, stride, map, rho, weights + start, source_weight, spectrum);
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
    const int nbands = psi.get_nbands();
    const int width = psi.get_nbasis();
    const T *orbitals = psi.get_pointer() - psi.get_psi_bias();
    const int npw = rhopw_dev_->npw;
    const int grid = exx_grid_size();
    const bool local = exx_grid_active();
    // Pair densities already include 1/Omega. Local batch FFTs also need 1/N per amplitude.
    const double norm = local ? 1.0 / grid / grid : 1.0;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const double scale = -0.5 * hybrid_alpha_ * ModuleBase::FOUR_PI * ModuleBase::e2 * norm / spin_deg;
    const double one = 1.0;
    const K_Vectors &kv = *source_points_;
    ct::Tensor stress(ct::DataType::DT_DOUBLE, device_, {6});
    stress.zero();
    ct::Tensor spectrum(ct::DataType::DT_DOUBLE, device_, {npw});
    ct::Tensor kernel(ct::DataType::DT_DOUBLE, device_, {6, npw});
    ct::Tensor weights(ct::DataType::DT_DOUBLE, device_, {nbands});
    const bool gpu = device_ == ct::DeviceType::GpuDevice;
    const std::size_t host_size = gpu ? kernel.NumElements() : 0;
    std::vector<double> host_kernel(host_size);
    double *host = gpu ? host_kernel.data() : kernel.data<double>();
    // Use current SCF occupations for both sides, including when ACE is active.
    const int nk = wfcpw->nks / kv.get_spin_mult();
    std::vector<std::vector<int>> bands(wfcpw->nks);
    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        active_bands(wg, ik, &bands[ik]);
    }
    std::vector<double> occupied(gpu ? nbands : 0);
    double *target_wg = gpu ? occupied.data() : weights.data<double>();
    std::vector<Tensor> zeros(nk);
    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        const int count = static_cast<int>(bands[ik].size());
        if (count == 0)
        {
            continue;
        }
        const T *psi_k = orbitals + static_cast<std::size_t>(ik) * nbands * width;
        cache_targets(ik, count, width, active_targets(psi_k, width, bands[ik]));
        for (int i = 0; i < count; ++i)
        {
            target_wg[i] = wg(ik, bands[ik][i]);
        }
        if (gpu)
        {
            Copy()(weights.data<double>(), target_wg, count);
        }
        // Spin partners have the same geometry even when the first channel is empty.
        const int k = ik % nk;
        if (ik == k || bands[k].empty())
        {
            zeros[k] = zero_tensor(k);
        }
        for (int iq = 0; iq < wfcpw->nks; ++iq)
        {
            if (isk[ik] != isk[iq] || bands[iq].empty())
            {
                continue;
            }
            spectrum.zero();
            const T *psi_q = orbitals + static_cast<std::size_t>(iq) * nbands * width;
            for (std::size_t j = 0; j < bands[iq].size(); ++j)
            {
                const int jb = bands[iq][j];
                const T *orbital = psi_mq_real;
                if (iq == ik)
                {
                    orbital = targets_.data<T>() + j * grid;
                }
                else
                {
                    wfc_to_real_exx(psi_q + static_cast<std::size_t>(jb) * width, iq);
                }
                add_pair_spectrum(count, weights.data<double>(), orbital, wg(iq, jb), spectrum.data<double>());
            }
            stress_kernel(ik, kv.kvec_c[iq], kv.kvec_d[iq], zeros[k], host);
            if (gpu)
            {
                Copy()(kernel.data<double>(), host, host_kernel.size());
            }
            ModuleBase::gemv_op<double, Device>()(
                'T', npw, 6, &scale, kernel.data<double>(), npw, spectrum.data<double>(), 1, &one,
                stress.data<double>(), 1);
        }
    }
    Tensor sum = {};
    base_device::memory::synchronize_memory_op<double, Cpu, Device>()(sum.data(), stress.data<double>(), 6);
    Parallel_Reduce::reduce_all(sum.data(), 6);
    ModuleBase::matrix sigma(3, 3);
    int index = 0;
    for (int a = 0; a < 3; ++a)
    {
        for (int b = a; b < 3; ++b)
        {
            sigma(a, b) = sum[index];
            sigma(b, a) = sum[index];
            ++index;
        }
    }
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
