#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace hamilt
{
namespace
{
using Vector = ModuleBase::Vector3<double>;

// All PW exchange paths use physical reciprocal coordinates in double precision.
constexpr double exx_q2_tol = 1e-8;

double exx_grid_weight(const Vector &q, const int *nmp)
{
    // The coarse subgrid is omitted, leaving 7/8 of the original grid.
    for (int axis = 0; axis < 3; ++axis)
    {
        const double coordinate = q[axis] * nmp[axis] * 0.5;
        if (std::abs(coordinate - std::round(coordinate)) >= 1e-6)
        {
            return 8.0 / 7.0;
        }
    }
    return 0.0;
}

// Evaluate the kernel without 4 pi e^2. Only the stress needs its Q^2 derivative.
double radial_kernel(
    const std::vector<CoulombTerm> &terms,
    const double qq,
    const double beta,
    double *deriv)
{
    double value = 0.0;
    double slope = 0.0;
    for (const CoulombTerm &term : terms)
    {
        if (beta > 0.0 && !term.gygi)
        {
            continue;
        }
        if (term.range2 == 0.0)
        {
            value += term.weight;
            continue;
        }
        // Differentiate the numerator before dividing the weighted sum by Q^2.
        const double x = term.range2 * qq;
        const double numerator = -std::expm1(-x);
        value += term.weight * numerator;
        if (deriv != nullptr)
        {
            slope += term.weight * term.range2 * (1.0 - numerator);
        }
    }
    value /= qq;
    if (deriv != nullptr)
    {
        *deriv = (slope - value) / qq;
    }
    if (beta > 0.0)
    {
        const double gaussian = std::exp(-beta * qq);
        if (deriv != nullptr)
        {
            *deriv = gaussian * (*deriv - beta * value);
        }
        value *= gaussian;
    }
    return value;
}

std::array<double, 6> radial_tensor(
    const std::vector<CoulombTerm> &terms,
    const Vector &q,
    const double qq,
    const double beta)
{
    double deriv = 0.0;
    const double value = radial_kernel(terms, qq, beta, &deriv);
    const double d = 2.0 * deriv;
    return {{value + d * q.x * q.x, d * q.x * q.y, d * q.x * q.z, value + d * q.y * q.y, d * q.y * q.z,
        value + d * q.z * q.z}};
}

// The bare erfc limit cancels its Gygi finite part. Fock contributes -h = beta.
double zero_limit(const std::vector<CoulombTerm> &terms, const double beta, const bool extrapolate)
{
    double limit = 0.0;
    if (!extrapolate)
    {
        for (const CoulombTerm &term : terms)
        {
            if (!term.gygi)
            {
                limit += term.weight * term.range2;
            }
            else if (term.range2 == 0.0)
            {
                limit += term.weight * beta;
            }
        }
    }
    return limit;
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::get_exx_potential(const int ik, const Vector &q_c, const Vector &q_d) const
{
    const ModulePW::PW_Basis &rho = *rhopw_dev_;
    const Vector dk = wfcpw->kvec_c[ik] - q_c;
    const Vector dd = wfcpw->kvec_d[ik] - q_d;
    const double zero = zero_pot_[ik % zero_pot_.size()];
    const double scale = -ModuleBase::FOUR_PI * ModuleBase::e2;
    Real *values = device_ == ct::DeviceType::GpuDevice ? host_pot_ : pot;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ig = 0; ig < rho.npw; ++ig)
    {
        const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
        const double qq = q.norm2();
        if (qq < exx_q2_tol)
        {
            values[ig] = static_cast<Real>(zero);
            continue;
        }
        const double grid = gamma_extrapolation ? exx_grid_weight(dd + rho.gdirect[ig], source_points_->nmp) : 1.0;
        values[ig] = grid == 0.0 ? Real(0) : static_cast<Real>(scale * grid * radial_kernel(terms_, qq, 0.0, nullptr));
    }
    if (device_ == ct::DeviceType::GpuDevice)
    {
        base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(pot, values, rho.npw);
    }
}

// Gygi quadrature uses the whole geometric source mesh, including empty bands.
// Source weights are normalized per spin for the potential. Their common scale
// cancels in the ratio of the stress sum to the sampled zero weight.
template <typename T, typename Device>
template <bool Stress>
double OperatorEXXPW<T, Device>::gygi_sum(const int ik, const double *weights, double *sum) const
{
    const ModulePW::PW_Basis &rho = *rhopw_dev_;
    const K_Vectors &kv = *source_points_;
    const bool distributed = kv.para_k.kpar > 1;
    const std::vector<Vector> &qc = distributed ? qvec_c_ : kv.kvec_c;
    const std::vector<Vector> &qd = distributed ? qvec_d_ : kv.kvec_d;
    const double beta = 10.0 / (source_basis_->gk_ecut * rho.tpiba2);
    constexpr int count = Stress ? 6 : 1;
    constexpr int width = count + 1;
    double sums[width] = {};
    for (int iq = 0; iq < kv.get_nkstot_nospin(); ++iq)
    {
        const Vector dk = wfcpw->kvec_c[ik] - qc[iq];
        const Vector dd = wfcpw->kvec_d[ik] - qd[iq];
        const double weight = weights[iq];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : sums[ : width])
#endif
        for (int ig = 0; ig < rho.npw; ++ig)
        {
            const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
            const double qq = q.norm2();
            if (qq < exx_q2_tol)
            {
                sums[count] += weight;
                continue;
            }
            const double grid = gamma_extrapolation ? exx_grid_weight(dd + rho.gdirect[ig], kv.nmp) : 1.0;
            if (grid == 0.0)
            {
                continue;
            }
            if (Stress)
            {
                const Tensor aux = radial_tensor(terms_, q, qq, beta);
                for (int i = 0; i < count; ++i)
                {
                    sums[i] += weight * grid * aux[i];
                }
            }
            else
            {
                sums[0] += weight * grid * radial_kernel(terms_, qq, beta, nullptr);
            }
        }
    }
    Parallel_Reduce::reduce_pool(sums, width);
    std::copy_n(sums, count, sum);
    return sums[count];
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::init_zero_pot()
{
    const K_Vectors &kv = *source_points_;
    const double beta = 10.0 / (source_basis_->gk_ecut * rhopw_dev_->tpiba2);
    const double limit = zero_limit(terms_, beta, gamma_extrapolation);
    const int nk = wfcpw->nks / kv.get_spin_mult();
    zero_pot_.assign(nk, -ModuleBase::FOUR_PI * ModuleBase::e2 * limit);
    bool gygi = false;
    double integral = 0.0;
    for (const CoulombTerm &term : terms_)
    {
        if (term.gygi)
        {
            gygi = true;
            const double full = 1.0 / std::sqrt(ModuleBase::PI * beta);
            const double tail = term.range2 == 0.0 ? 0.0 : 1.0 / std::sqrt(ModuleBase::PI * (beta + term.range2));
            integral += term.weight * (full - tail);
        }
    }
    if (!gygi)
    {
        return;
    }
    const Parallel_Kpoints &pools = kv.para_k;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const int nq = kv.get_nkstot_nospin();
    std::vector<double> weights(nq, 0.0);
    if (pools.kpar == 1 || my_rank_ == pools.get_startpro_pool(pools.my_pool))
    {
        const int start = pools.kpar == 1 ? 0 : pools.startk_pool[pools.my_pool];
        for (int iq = 0; iq < kv.get_nks() / kv.get_spin_mult(); ++iq)
        {
            weights[start + iq] = kv.wk[iq] / spin_deg;
        }
    }
    if (pools.kpar > 1)
    {
        Parallel_Reduce::reduce_all(weights.data(), nq);
    }
    for (int ik = 0; ik < nk; ++ik)
    {
        double sum = 0.0;
        const double z = gygi_sum<false>(ik, weights.data(), &sum);
        if (z > 0.0)
        {
            zero_pot_[ik] += ModuleBase::e2 * (ModuleBase::FOUR_PI * sum - ucell->omega * integral) / z;
        }
    }
}

template <typename T, typename Device>
typename OperatorEXXPW<T, Device>::Tensor OperatorEXXPW<T, Device>::zero_tensor(const int ik) const
{
    const double beta = 10.0 / (source_basis_->gk_ecut * rhopw_dev_->tpiba2);
    const double limit = zero_limit(terms_, beta, gamma_extrapolation);
    Tensor zero = {{limit, 0.0, 0.0, limit, 0.0, limit}};
    if (std::any_of(terms_.begin(), terms_.end(), [](const CoulombTerm &term) { return term.gygi; }))
    {
        // The analytic integral cancels its own volume derivative in the stress.
        Tensor sum = {};
        const double z = gygi_sum<true>(ik, source_points_->wk.data(), sum.data());
        if (z > 0.0)
        {
            for (int i = 0; i < 6; ++i)
            {
                zero[i] -= sum[i] / z;
            }
        }
    }
    return zero;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::stress_kernel(
    const int ik,
    const Vector &q_c,
    const Vector &q_d,
    const Tensor &zero,
    double *kernel) const
{
    const ModulePW::PW_Basis &rho = *rhopw_dev_;
    const Vector dk = wfcpw->kvec_c[ik] - q_c;
    const Vector dd = wfcpw->kvec_d[ik] - q_d;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ig = 0; ig < rho.npw; ++ig)
    {
        const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
        const double qq = q.norm2();
        const bool origin = qq < exx_q2_tol;
        const double grid =
            gamma_extrapolation && !origin ? exx_grid_weight(dd + rho.gdirect[ig], source_points_->nmp) : 1.0;
        const Tensor tensor = origin ? zero : (grid == 0.0 ? Tensor{} : radial_tensor(terms_, q, qq, 0.0));
        for (int i = 0; i < 6; ++i)
        {
            kernel[i * rho.npw + ig] = grid * tensor[i];
        }
    }
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
