#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace hamilt
{
namespace
{
using Vector = ModuleBase::Vector3<double>;
using Tensor = std::array<double, 6>; // xx, xy, xz, yy, yz, zz

struct CoulombTerm
{
    double weight;
    double range2; // 1/(4 mu^2) for erfc, zero for full exchange
    bool gygi;
};

std::vector<CoulombTerm> coulomb_terms(const CoulombParam &params)
{
    std::vector<CoulombTerm> terms;
    for (const CoulombParam::value_type &group : params)
    {
        const bool screened = group.first == Conv_Coulomb_Pot_K::Coulomb_Type::Erfc;
        for (const std::map<std::string, std::string> &param : group.second)
        {
            const double mu = screened ? std::stod(param.at("omega")) : 0.0;
            const double range2 = screened ? 0.25 / (mu * mu) : 0.0;
            const bool gygi = !screened || param.at("singularity_correction") == "gygi";
            const double weight = std::stod(param.at("alpha"));
            terms.push_back({weight, range2, gygi});
        }
    }
    return terms;
}

// Return delta_ab V + 2 Q_a Q_b dV/d(Q^2), without the common 4 pi e^2.
// Positive beta selects the Gaussian auxiliary function instead of V.
Tensor radial_tensor(const Vector &q, const std::vector<CoulombTerm> &terms, const double beta)
{
    const double qq = q.norm2();
    double value = 0.0;
    double deriv = 0.0;
    for (const CoulombTerm &term : terms)
    {
        if (beta > 0.0 && !term.gygi)
        {
            continue;
        }
        const double x = term.range2 * qq;
        const double numerator = term.range2 == 0.0 ? 1.0 : -std::expm1(-x);
        const double v = numerator / qq;
        value += term.weight * v;
        deriv += term.weight * (term.range2 * std::exp(-x) - v) / qq;
    }
    if (beta > 0.0)
    {
        const double gaussian = std::exp(-beta * qq);
        deriv = gaussian * (deriv - beta * value);
        value *= gaussian;
    }
    const double d = 2.0 * deriv;
    return {{value + d * q.x * q.x, d * q.x * q.y, d * q.x * q.z, value + d * q.y * q.y, d * q.y * q.z,
        value + d * q.z * q.z}};
}

// In the stress the analytic Gygi integral cancels its own volume derivative.
// The remaining discrete sum uses one geometric q mesh, even for an empty spin channel.
Tensor zero_tensor(
    const std::vector<CoulombTerm> &terms,
    const ModulePW::PW_Basis_K &wfc,
    const ModulePW::PW_Basis &rho,
    const K_Vectors &kv,
    const int ik,
    const bool extrapolate)
{
    const double beta = 10.0 / (wfc.gk_ecut * rho.tpiba * rho.tpiba);
    double diagonal = 0.0;
    bool gygi = false;
    for (const CoulombTerm &term : terms)
    {
        gygi = gygi || term.gygi;
        // The screened Gygi finite part cancels the bare erfc limit.
        if (!extrapolate)
        {
            if (!term.gygi)
            {
                diagonal += term.weight * term.range2;
            }
            else if (term.range2 == 0.0)
            {
                diagonal += term.weight * beta;
            }
        }
    }
    Tensor zero = {{diagonal, 0.0, 0.0, diagonal, 0.0, diagonal}};
    if (!gygi)
    {
        return zero;
    }
    // The spin degeneracy cancels between the quadrature and the sampled zero weight.
    const int nq = kv.get_nks() / kv.get_spin_mult();
    double sums[7] = {}; // six tensor entries and the sampled zero weight
    for (int iq = 0; iq < nq; ++iq)
    {
        const Vector dk = wfc.kvec_c[ik] - kv.kvec_c[iq];
        const Vector dd = wfc.kvec_d[ik] - kv.kvec_d[iq];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : sums[ : 7])
#endif
        for (int ig = 0; ig < rho.npw; ++ig)
        {
            const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
            if (q.norm2() < exx_q2_tol)
            {
                sums[6] += kv.wk[iq];
                continue;
            }
            const Vector direct = dd + rho.gdirect[ig];
            const double grid = extrapolate ? exx_grid_weight(direct, kv.nmp) : 1.0;
            const Tensor aux = radial_tensor(q, terms, beta);
            for (int i = 0; i < 6; ++i)
            {
                sums[i] += kv.wk[iq] * grid * aux[i];
            }
        }
    }
    Parallel_Reduce::reduce_pool(sums, 7);
    if (sums[6] > 0.0)
    {
        for (int i = 0; i < 6; ++i)
        {
            zero[i] -= sums[i] / sums[6];
        }
    }
    return zero;
}

// Columns of the npw x 6 matrix are contiguous for the final BLAS contraction.
void stress_kernel(
    const std::vector<CoulombTerm> &terms,
    const ModulePW::PW_Basis &rho,
    const K_Vectors &kv,
    const int ik,
    const int iq,
    const bool extrapolate,
    const Tensor &zero,
    double *kernel)
{
    const Vector dk = kv.kvec_c[ik] - kv.kvec_c[iq];
    const Vector dd = kv.kvec_d[ik] - kv.kvec_d[iq];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ig = 0; ig < rho.npw; ++ig)
    {
        const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
        const bool origin = q.norm2() < exx_q2_tol;
        const Vector direct = dd + rho.gdirect[ig];
        const double grid = extrapolate && !origin ? exx_grid_weight(direct, kv.nmp) : 1.0;
        const Tensor tensor = origin ? zero : radial_tensor(q, terms, 0.0);
        for (int i = 0; i < 6; ++i)
        {
            kernel[i * rho.npw + ig] = grid * tensor[i];
        }
    }
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::pair_spectrum(
    const int ik,
    const int iq,
    const int count,
    const double *weights,
    const T *source,
    const int width,
    const ModuleBase::matrix &wg,
    double *spectrum) const
{
    const int npw = rhopw_dev_->npw;
    const int grid = exx_grid_size();
    const int chunk = exx_band_chunk(count);
    const bool local = exx_grid_active();
    const int stride = local ? grid : npw;
    const int *map = local ? active_map_rho() : nullptr;
    for (int jb = 0; jb < wg.nc; ++jb)
    {
        const double weight = wg(iq, jb);
        if (skip_exx_band(weight))
        {
            continue;
        }
        const T *orbital = psi_mq_real;
        if (ik == iq)
        {
            orbital = targets_.data<T>() + static_cast<std::size_t>(jb) * grid;
        }
        else
        {
            const T *coeff = source + static_cast<std::size_t>(jb) * width;
            wfc_to_real_exx(coeff, iq);
        }
        for (int start = 0; start < count; start += chunk)
        {
            const int remaining = count - start;
            const int size = std::min(chunk, remaining);
            const T *rho = pair_densities(start, size, 0, orbital, grid);
            const double *batch_weights = weights + start;
            exx_cal_energy_op<Real, Device>().add_pair_norms(
                size, npw, stride, map, rho, batch_weights, weight, spectrum);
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
    const std::vector<CoulombTerm> terms = coulomb_terms(coulomb_param_);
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
    std::vector<double> occupied(nbands, 0.0);
    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        // Use the current SCF states on both sides, including when ACE was used to solve the bands.
        int count = 0;
        for (int ib = 0; ib < nbands; ++ib)
        {
            occupied[ib] = skip_exx_band(wg(ik, ib)) ? 0.0 : wg(ik, ib);
            if (occupied[ib] != 0.0)
            {
                count = ib + 1;
            }
        }
        if (count == 0)
        {
            continue;
        }
        const T *target = orbitals + static_cast<std::size_t>(ik) * nbands * width;
        cache_targets(ik, count, width, target);
        Copy()(weights.data<double>(), occupied.data(), count);
        const Tensor zero = zero_tensor(terms, *wfcpw, *rhopw_dev_, kv, ik, gamma_extrapolation);
        for (int iq = 0; iq < wfcpw->nks; ++iq)
        {
            if (isk[ik] != isk[iq])
            {
                continue;
            }
            spectrum.zero();
            const T *source = orbitals + static_cast<std::size_t>(iq) * nbands * width;
            pair_spectrum(ik, iq, count, weights.data<double>(), source, width, wg, spectrum.data<double>());
            stress_kernel(terms, *rhopw_dev_, kv, ik, iq, gamma_extrapolation, zero, host);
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
