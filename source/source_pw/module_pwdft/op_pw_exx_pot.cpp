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

double exx_grid_weight(const Vector &dd, const Vector &g, const int *nmp)
{
    const Vector q = dd + g;
    // The coarse subgrid is omitted, leaving 7/8 of the original grid.
    for (int axis = 0; axis < 3; ++axis)
    {
        const double coordinate = q[axis] * nmp[axis] * 0.5;
        const double residual = coordinate - std::round(coordinate);
        if (std::abs(residual) >= 1e-6)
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
        if (beta > 0.0 && !uses_gygi(term))
        {
            continue;
        }
        if (term.range2 == 0.0)
        {
            value += term.weight;
            continue;
        }
        // Differentiate the numerator before dividing the weighted sum by Q^2.
        const double exponent = -(term.range2 * qq);
        const double numerator = -std::expm1(exponent);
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
        const double exponent = -beta * qq;
        const double gaussian = std::exp(exponent);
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
            if (term.correction == Singularity::Limits)
            {
                limit += term.weight * term.range2;
            }
            else if (uses_gygi(term) && term.range2 == 0.0)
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
        const double gamma_weight =
            gamma_extrapolation ? exx_grid_weight(dd, rho.gdirect[ig], source_points_->nmp) : 1.0;
        values[ig] = gamma_weight == 0.0
                         ? Real(0)
                         : static_cast<Real>(scale * gamma_weight * radial_kernel(terms_, qq, 0.0, nullptr));
    }
    if (device_ == ct::DeviceType::GpuDevice)
    {
        base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(pot, values, rho.npw);
    }
}

// Gygi quadrature uses the whole geometric source mesh even for an empty spin channel.
template <typename T, typename Device>
template <bool Stress>
double OperatorEXXPW<T, Device>::gygi_sum(const int ik, double *sum) const
{
    const ModulePW::PW_Basis &rho = *rhopw_dev_;
    const K_Vectors &kv = *source_points_;
    const bool use_global_q = has_reduced_q_ || kv.para_k.kpar > 1;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const std::vector<Vector> &qc = use_global_q ? qvec_c_ : kv.kvec_c;
    const std::vector<Vector> &qd = use_global_q ? qvec_d_ : kv.kvec_d;
    const int nq = use_global_q ? static_cast<int>(qc.size()) : (kv.get_nkstot() / kv.get_spin_mult());
    const double beta = 10.0 / (source_basis_->gk_ecut * rho.tpiba2);
    constexpr int count = Stress ? 6 : 1;
    constexpr int width = count + 1;
    double sums[width] = {};
    for (int iq = 0; iq < nq; ++iq)
    {
        const Vector dk = wfcpw->kvec_c[ik] - qc[iq];
        const Vector dd = wfcpw->kvec_d[ik] - qd[iq];
        const double weight = use_global_q ? q_weights_[iq] : kv.wk[iq] / spin_deg;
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
            const double gamma_weight = gamma_extrapolation ? exx_grid_weight(dd, rho.gdirect[ig], kv.nmp) : 1.0;
            if (gamma_weight == 0.0)
            {
                continue;
            }
            if (Stress)
            {
                const Tensor aux = radial_tensor(terms_, q, qq, beta);
                for (int i = 0; i < count; ++i)
                {
                    sums[i] += weight * gamma_weight * aux[i];
                }
            }
            else
            {
                sums[0] += weight * gamma_weight * radial_kernel(terms_, qq, beta, nullptr);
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
    init_pool_grid();
    const K_Vectors &kv = *source_points_;
    const double beta = 10.0 / (source_basis_->gk_ecut * rhopw_dev_->tpiba2);
    const double limit = zero_limit(terms_, beta, gamma_extrapolation);
    const int nk = wfcpw->nks / kv.get_spin_mult();
    const double limit_pot = -ModuleBase::FOUR_PI * ModuleBase::e2 * limit;
    zero_pot_.assign(nk, limit_pot);
    bool has_gygi = false;
    double integral = 0.0;
    for (const CoulombTerm &term : terms_)
    {
        if (uses_gygi(term))
        {
            has_gygi = true;
            const double pi_beta = ModuleBase::PI * beta;
            const double full = 1.0 / std::sqrt(pi_beta);
            double tail = 0.0;
            if (term.range2 != 0.0)
            {
                const double pi_beta_tail = ModuleBase::PI * (beta + term.range2);
                tail = 1.0 / std::sqrt(pi_beta_tail);
            }
            integral += term.weight * (full - tail);
        }
    }
    if (!has_gygi)
    {
        return;
    }
    for (int ik = 0; ik < nk; ++ik)
    {
        double sum = 0.0;
        const double zero_weight = gygi_sum<false>(ik, &sum);
        if (zero_weight > 0.0)
        {
            zero_pot_[ik] += ModuleBase::e2 * (ModuleBase::FOUR_PI * sum - ucell->omega * integral) / zero_weight;
        }
    }
}

template <typename T, typename Device>
typename OperatorEXXPW<T, Device>::Tensor OperatorEXXPW<T, Device>::stress_q0(const int ik) const
{
    const double beta = 10.0 / (source_basis_->gk_ecut * rhopw_dev_->tpiba2);
    const double limit = zero_limit(terms_, beta, gamma_extrapolation);
    Tensor zero = {{limit, 0.0, 0.0, limit, 0.0, limit}};
    if (std::any_of(terms_.begin(), terms_.end(), uses_gygi))
    {
        // The analytic integral cancels its own volume derivative in the stress.
        Tensor sum = {};
        const double zero_weight = gygi_sum<true>(ik, sum.data());
        if (zero_weight > 0.0)
        {
            for (int i = 0; i < 6; ++i)
            {
                zero[i] -= sum[i] / zero_weight;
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
        const double gamma_weight =
            gamma_extrapolation && !origin ? exx_grid_weight(dd, rho.gdirect[ig], source_points_->nmp) : 1.0;
        const Tensor tensor = origin ? zero : (gamma_weight == 0.0 ? Tensor{} : radial_tensor(terms_, q, qq, 0.0));
        for (int i = 0; i < 6; ++i)
        {
            kernel[i * rho.npw + ig] = gamma_weight * tensor[i];
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::velocity_kernel(
    const int ik,
    const Vector &q_c,
    const Vector &q_d,
    Real *kernel) const
{
    const ModulePW::PW_Basis &rho = *rhopw_dev_;
    const Vector dk = wfcpw->kvec_c[ik] - q_c;
    const Vector dd = wfcpw->kvec_d[ik] - q_d;
    const int npw = rho.npw;
    const int total = 3 * npw;
    std::vector<Real> host;
    Real *values = kernel;
    if (device_ == ct::DeviceType::GpuDevice)
    {
        host.assign(total, Real(0));
        values = host.data();
    }
    const double base_scale = -ModuleBase::FOUR_PI * ModuleBase::e2 * 2.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ig = 0; ig < npw; ++ig)
    {
        const Vector q = (dk + rho.gcar[ig]) * rho.tpiba;
        const double qq = q.norm2();
        if (qq < exx_q2_tol)
        {
            // The derivative dV/dK is odd in K and vanishes at K = 0.
            values[ig] = Real(0);
            values[npw + ig] = Real(0);
            values[2 * npw + ig] = Real(0);
            continue;
        }
        const double gamma_weight =
            gamma_extrapolation ? exx_grid_weight(dd, rho.gdirect[ig], source_points_->nmp) : 1.0;
        if (gamma_weight == 0.0)
        {
            values[ig] = Real(0);
            values[npw + ig] = Real(0);
            values[2 * npw + ig] = Real(0);
            continue;
        }
        double deriv = 0.0;
        radial_kernel(terms_, qq, 0.0, &deriv);
        const double prefactor = base_scale * gamma_weight * deriv;
        for (int dir = 0; dir < 3; ++dir)
        {
            values[dir * npw + ig] = static_cast<Real>(prefactor * q[dir]);
        }
    }
    if (device_ == ct::DeviceType::GpuDevice)
    {
        base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(kernel, values, total);
    }
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
