#include "sto_spectral_bounds.h"
#include <functional>
#include "source_base/module_external/lapack_connector.h"
#include "source_base/tool_quit.h"

#include "source_base/module_device/memory_op.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

namespace ModuleIO
{
namespace
{

/// Eigenvalues of a real symmetric matrix by the cyclic Jacobi method.
/// The matrix is the Lanczos tridiagonal (m <= nsteps, a few dozen), so a plain
/// rotation sweep is enough and this module stays free of a LAPACK dependency;
/// it also runs on the host while the Lanczos vectors live on the device.
struct SymEig
{
    std::vector<double> values;  ///< ascending eigenvalues
    std::vector<double> vectors; ///< row-major, column j is the eigenvector of values[j]
};

SymEig symmetric_eigen(std::vector<double> a, const int m)
{
    std::vector<double> v(m * m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        v[i * m + i] = 1.0;
    }
    for (int sweep = 0; sweep < 100; ++sweep)
    {
        double off = 0.0;
        for (int p = 0; p < m; ++p)
        {
            for (int q = p + 1; q < m; ++q)
            {
                off += a[p * m + q] * a[p * m + q];
            }
        }
        if (off < 1.0e-30)
        {
            break;
        }
        for (int p = 0; p < m; ++p)
        {
            for (int q = p + 1; q < m; ++q)
            {
                const double apq = a[p * m + q];
                if (std::fabs(apq) < 1.0e-300)
                {
                    continue;
                }
                const double theta = 0.5 * (a[q * m + q] - a[p * m + p]) / apq;
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (int k = 0; k < m; ++k)
                {
                    const double akp = a[k * m + p];
                    const double akq = a[k * m + q];
                    a[k * m + p] = c * akp - s * akq;
                    a[k * m + q] = s * akp + c * akq;
                }
                for (int k = 0; k < m; ++k)
                {
                    const double apk = a[p * m + k];
                    const double aqk = a[q * m + k];
                    a[p * m + k] = c * apk - s * aqk;
                    a[q * m + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < m; ++k)
                {
                    const double vkp = v[k * m + p];
                    const double vkq = v[k * m + q];
                    v[k * m + p] = c * vkp - s * vkq;
                    v[k * m + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    // sort the diagonal values and carry the eigenvectors along
    std::vector<int> order(m);
    for (int i = 0; i < m; ++i)
    {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&a, m](int i, int j) { return a[i * m + i] < a[j * m + j]; });
    SymEig out;
    out.values.resize(m);
    out.vectors.assign(m * m, 0.0);
    for (int j = 0; j < m; ++j)
    {
        const int src = order[j];
        out.values[j] = a[src * m + src];
        for (int i = 0; i < m; ++i)
        {
            out.vectors[i * m + j] = v[i * m + src];
        }
    }
    return out;
}

struct HermEig
{
    std::vector<double> values;
    std::vector<std::complex<double>> vectors;
};

HermEig hermitian_eigen(const std::vector<std::complex<double>>& a, const int m)
{
    ModuleBase::ComplexMatrix matrix(m, m);
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            matrix(i, j) = a[i * m + j];
        }
    }
    HermEig result;
    result.values.resize(m);
    result.vectors.resize(m * m);
    const int lwork = std::max(1, 2 * m - 1);
    std::vector<std::complex<double>> work(lwork);
    std::vector<double> rwork(std::max(1, 3 * m - 2));
    int info = 0;
    LapackConnector::zheev('V', 'U', m, matrix, m, result.values.data(), work.data(), lwork, rwork.data(), &info);
    if (info != 0)
    {
        ModuleBase::WARNING_QUIT("hermitian_eigen", "Nonlocal spectral decomposition failed");
    }
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            result.vectors[i * m + j] = matrix(i, j);
        }
    }
    return result;
}

} // namespace

template <typename Device>
RangeBounds lanczos_spectral_bounds(
        const std::function<void(std::complex<double>* in, std::complex<double>* out, const int nbands)>& apply_H,
        const int n,
        const int nsteps,
        const double tol,
        const double margin,
        const int pool_rank,
        const unsigned probe_seed,
        const bool lower_only,
        const bool reorth,
        const std::complex<double>* start,
        const int nvalid_in)
{
    using syncmem_complex_h2d_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>;
    using syncmem_complex_d2h_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, Device>;
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>;
    using resmem_complex_op = base_device::memory::resize_memory_op<std::complex<double>, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<std::complex<double>, Device>;
    using resmem_var_op = base_device::memory::resize_memory_op<double, Device>;
    using delmem_var_op = base_device::memory::delete_memory_op<double, Device>;
    using ct_Device = typename container::PsiToContainer<Device>::type;

    RangeBounds bounds;
    if (n <= 0 || nsteps < 2)
    {
        return bounds;
    }
    const std::chrono::steady_clock::time_point t_begin = std::chrono::steady_clock::now();
    // The step count must not depend on any per-rank quantity: a difference of one
    // hPsi call between ranks desynchronises the pool collectives inside hPsi.
    double dimension = nvalid_in >= 0 ? nvalid_in : n;

#ifdef __MPI
    Parallel_Reduce::reduce_pool(dimension);
#endif
    const int m_max = std::min(nsteps, static_cast<int>(2 * dimension));
    const int inc = 1;
    // hPsi works on npwk_max-long vectors, but only the first `nvalid` entries are
    // physical plane waves; the rest is rank-dependent padding.  Every inner product
    // must therefore run over `nvalid` entries only.
    const int nval = nvalid_in >= 0 ? nvalid_in : n;

    std::complex<double>* q = nullptr;
    std::complex<double>* w = nullptr;
    std::complex<double>* v = nullptr; // Ritz vector (must not alias q: q is rebuilt for the second end)
    resmem_complex_op()(q, static_cast<size_t>(m_max) * n);
    resmem_complex_op()(w, n);
    resmem_complex_op()(v, n);
    double* dot_device = nullptr;
    resmem_var_op()(dot_device, 1);

    // Local dot of the physical part; `dot_pool` sums it over the pool.  The Lanczos
    // recurrence is only a Lanczos recurrence when the inner products are global:
    // partial sums make the computed tridiagonal a Rayleigh quotient of no subspace,
    // and the Ritz values lose their variational property (they may even leave the
    // spectrum, which is what once produced a wrong interval).
    std::function<double(const std::complex<double>*, const std::complex<double>*)> dot_local = [&](const std::complex<double>* a, const std::complex<double>* b) -> double {
        container::kernels::blas_dot<double, ct_Device>()(2 * nval, (const double*)a, inc, (const double*)b, inc,
                                                          dot_device);
        double value = 0.0;
        syncmem_var_d2h_op()(&value, dot_device, 1);
        return value;
    };
    std::function<double(const std::complex<double>*, const std::complex<double>*)> dot_pool = [&](const std::complex<double>* a, const std::complex<double>* b) -> double {
        double value = dot_local(a, b);
#ifdef __MPI
        Parallel_Reduce::reduce_pool(value);
#endif
        return value;
    };
    std::function<void(double, const std::complex<double>*, std::complex<double>*)> axpy = [&](const double alpha, const std::complex<double>* x, std::complex<double>* y) {
        const std::complex<double> a(alpha, 0.0);
        container::kernels::blas_axpy<std::complex<double>, ct_Device>()(n, &a, x, inc, y, inc);
    };
    std::function<void(double, std::complex<double>*)> scal = [&](const double alpha, std::complex<double>* x) {
        const std::complex<double> a(alpha, 0.0);
        container::kernels::blas_scal<std::complex<double>, ct_Device>()(n, &a, x, inc);
    };

    std::vector<std::complex<double>> host(n, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> tmp_host(n, std::complex<double>(0.0, 0.0));
    if (start != nullptr)
    {
        syncmem_complex_d2h_op()(host.data(), start, nval);
    }
    else
    {
        // local, deterministic generator: std::rand() is shared with the rest of the
        // code (orbital initialisation, seeds), so its state must not be touched here.
        // Different pool ranks need different streams: repeated local blocks can
        // be orthogonal to an entire spectral subspace.
        const unsigned rank_seed = 0x9E3779B9u * static_cast<unsigned>(pool_rank);
        std::mt19937 rng(0x5EED0000u + probe_seed + rank_seed);
        std::uniform_real_distribution<double> uni(-0.5, 0.5);
        for (int i = 0; i < nval; ++i)
        {
            host[i] = std::complex<double>(uni(rng), uni(rng));
        }
    }
    syncmem_complex_h2d_op()(q, host.data(), n);
    const double init_norm = std::sqrt(std::max(dot_pool(q, q), 1.0e-300));
    scal(1.0 / init_norm, q);

    std::vector<double> alpha(m_max, 0.0);
    std::vector<double> beta(m_max, 0.0);
    SymEig final_eig;
    int final_eig_size = 0;
    double ritz_min = std::numeric_limits<double>::max();
    double ritz_max = -std::numeric_limits<double>::max();

    for (int j = 0; j < m_max; ++j)
    {
        std::complex<double>* qj = q + static_cast<size_t>(j) * n;
        apply_H(qj, w, 1); // w = H q_j

        alpha[j] = dot_pool(qj, w);
        axpy(-alpha[j], qj, w);
        if (j > 0)
        {
            axpy(-beta[j - 1], q + static_cast<size_t>(j - 1) * n, w);
        }
        if (reorth)
        {
            // only reached when the caller asks for it: O(m^2) inner products
            for (int pass = 0; pass < 2; ++pass)
            {
                for (int i = 0; i <= j; ++i)
                {
                    std::complex<double>* qi = q + static_cast<size_t>(i) * n;
                    const double proj = dot_pool(qi, w);
                    if (proj != 0.0)
                    {
                        axpy(-proj, qi, w);
                    }
                }
            }
        }
        beta[j] = std::sqrt(std::max(dot_pool(w, w), 0.0));
        bounds.steps = j + 1;

        // Diagonalise the tridiagonal only now and then: the extreme Ritz values are
        // what the caller needs, and a Jacobi decomposition at every one of the steps
        // dominated the cost of the whole estimator.
        const bool do_eig = (j + 1 == m_max) || ((j + 1) % 10 == 0);
        if (do_eig)
        {
            const int m = j + 1;
            std::vector<double> tri(m * m, 0.0);
            for (int i = 0; i < m; ++i)
            {
                tri[i * m + i] = alpha[i];
                if (i + 1 < m)
                {
                    tri[i * m + i + 1] = beta[i];
                    tri[(i + 1) * m + i] = beta[i];
                }
            }
            final_eig = symmetric_eigen(tri, m);
            final_eig_size = m;
            const SymEig& eig = final_eig;
            // the extremes are tracked over the whole run: Ritz values are always
            // inside the spectrum, so taking the minimum/maximum over the iterations
            // can only improve the estimate, never break it
            ritz_min = std::min(ritz_min, eig.values.front());
            ritz_max = std::max(ritz_max, eig.values.back());
            bounds.ritz_min = ritz_min;
            bounds.ritz_max = ritz_max;
            bounds.emin = ritz_min;
            bounds.emax = ritz_max;
            const double res_lo = std::fabs(beta[j] * eig.vectors[(m - 1) * m + 0]);
            const double res_hi = std::fabs(beta[j] * eig.vectors[(m - 1) * m + (m - 1)]);
            bounds.emin_change = res_lo;
            bounds.emax_change = res_hi;
            bounds.converged = ((lower_only ? res_lo : std::max(res_lo, res_hi)) < tol);
        }

        if (j + 1 < m_max)
        {
            std::complex<double>* qnext = q + static_cast<size_t>(j + 1) * n;
            if (beta[j] > 1.0e-10)
            {
                container::kernels::blas_copy<std::complex<double>, ct_Device>()(n, w, inc, qnext, inc);
                scal(1.0 / beta[j], qnext);
            }
            else
            {
                // The Krylov space is exhausted (small basis, few plane waves): a fresh
                // direction keeps the number of hPsi calls fixed instead of dividing by
                // zero.  beta[j] = 0 makes the tridiagonal block diagonal, which is the
                // correct Lanczos bookkeeping for a restarted run.
                beta[j] = 0.0;
                const unsigned rank_seed = 0x9E3779B9u * static_cast<unsigned>(pool_rank);
                std::mt19937 rng_r(0x5EED0000u + 7919u * static_cast<unsigned>(j + 1) + probe_seed + rank_seed);
                std::uniform_real_distribution<double> uni_r(-0.5, 0.5);
                for (int i = 0; i < nval; ++i)
                {
                    host[i] = std::complex<double>(uni_r(rng_r), uni_r(rng_r));
                }
                for (int i = nval; i < n; ++i)
                {
                    host[i] = std::complex<double>(0.0, 0.0);
                }
                syncmem_complex_h2d_op()(qnext, host.data(), n);
                for (int pass = 0; pass < 2; ++pass)
                {
                    for (int i = 0; i <= j; ++i)
                    {
                        std::complex<double>* qi = q + static_cast<size_t>(i) * n;
                        const double proj = dot_pool(qi, qnext);
                        if (proj != 0.0)
                        {
                            axpy(-proj, qi, qnext);
                        }
                    }
                }
                const double nrm = std::sqrt(std::max(dot_pool(qnext, qnext), 0.0));
                if (nrm < 1.0e-10) { break; }
                scal(1.0 / nrm, qnext);
            }
        }
    }

    // Residuals measure distance to some eigenvalue, not necessarily a spectral
    // endpoint. They help track resolved edges; callers still validate growth and
    // use the operator bracket when needed.
    double theta_lo = bounds.ritz_min;
    double theta_hi = bounds.ritz_max;
    double res_lo = 0.0;
    double res_hi = 0.0;
    if (bounds.steps >= 2)
    {
        const int m = bounds.steps;
        if (final_eig_size != m)
        {
            std::vector<double> tri(m * m, 0.0);
            for (int i = 0; i < m; ++i)
            {
                tri[i * m + i] = alpha[i];
                if (i + 1 < m)
                {
                    tri[i * m + i + 1] = beta[i];
                    tri[(i + 1) * m + i] = beta[i];
                }
            }
            final_eig = symmetric_eigen(tri, m);
        }
        const SymEig& eig = final_eig;
        for (int end = 0; end < 2; ++end)
        {
            const int col = (end == 0) ? 0 : (m - 1);
            std::vector<std::complex<double>> y(m);
            for (int i = 0; i < m; ++i)
            {
                y[i] = std::complex<double>(eig.vectors[i * m + col], 0.0);
            }
            // v = sum_i y_i q_i
            for (int i = 0; i < n; ++i)
            {
                host[i] = std::complex<double>(0.0, 0.0);
            }
            for (int i = 0; i < m; ++i)
            {
                const double yi = y[i].real();
                if (yi == 0.0)
                {
                    continue;
                }
                const std::complex<double>* qi = q + static_cast<size_t>(i) * n;
                syncmem_complex_d2h_op()(tmp_host.data(), qi, n);
                for (int p = 0; p < nval; ++p)
                {
                    host[p] += yi * tmp_host[p];
                }
            }
            syncmem_complex_h2d_op()(v, host.data(), n);
            apply_H(v, w, 1);
            const double theta = dot_pool(v, w);
            axpy(-theta, v, w);
            const double res = std::sqrt(std::max(dot_pool(w, w), 0.0));
            if (end == 0)
            {
                theta_lo = theta;
                res_lo = res;
            }
            else
            {
                theta_hi = theta;
                res_hi = res;
            }
        }
    }
    bounds.ritz_min = theta_lo;
    bounds.ritz_max = theta_hi;
    bounds.emin = theta_lo - res_lo;
    bounds.emax = theta_hi + res_hi;
    bounds.emin_change = res_lo;
    bounds.emax_change = res_hi;

    delmem_var_op()(dot_device);
    delmem_complex_op()(w);
    delmem_complex_op()(v);
    delmem_complex_op()(q);

    bounds.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
    // `margin` is kept in the interface for the unit tests only; the production call
    // sites pass 0.0.  The interval includes the measured Ritz residuals.
    if (margin > 0.0)
    {
        bounds.emin -= margin;
        bounds.emax += margin;
    }
    // identical bounds on every rank of the pool: the caller branches on them, and the
    // cross-pool unification happens at a synchronised point
// All Ritz values and residual norms already use pool-wide inner products.
    // Each rank therefore has the same endpoints; no further reduction is needed.
    return bounds;
}

template RangeBounds lanczos_spectral_bounds<base_device::DEVICE_CPU>(
        const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
        const int n,
        const int nsteps,
        const double tol,
        const double margin,
        const int pool_rank,
        const unsigned probe_seed,
        const bool lower_only,
        const bool reorth,
        const std::complex<double>* start,
        const int nvalid);
#if ((defined __CUDA) || (defined __ROCM))
template RangeBounds lanczos_spectral_bounds<base_device::DEVICE_GPU>(
        const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
        const int n,
        const int nsteps,
        const double tol,
        const double margin,
        const int pool_rank,
        const unsigned probe_seed,
        const bool lower_only,
        const bool reorth,
        const std::complex<double>* start,
        const int nvalid);
#endif


template <typename Device>
double chebyshev_growth_check(
        const std::function<void(std::complex<double>* in, std::complex<double>* out, const int nbands)>& apply_H,
        const int n,
        const int m,
        const double emin,
        const double emax,
        const std::complex<double>* start,
        const int nvalid_in)
{
    using syncmem_complex_h2d_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>;
    using syncmem_complex_d2h_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, Device>;
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>;
    using resmem_complex_op = base_device::memory::resize_memory_op<std::complex<double>, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<std::complex<double>, Device>;
    using resmem_var_op = base_device::memory::resize_memory_op<double, Device>;
    using delmem_var_op = base_device::memory::delete_memory_op<double, Device>;
    using ct_Device = typename container::PsiToContainer<Device>::type;

    if (n <= 0 || m < 1 || !(emax > emin) || start == nullptr)
    {
        return 0.0;
    }
    const int inc = 1;
    const int nval = nvalid_in >= 0 ? nvalid_in : n;
    std::complex<double>* v1 = nullptr;
    std::complex<double>* v2 = nullptr;
    std::complex<double>* tmp = nullptr;
    resmem_complex_op()(v1, n);
    resmem_complex_op()(v2, n);
    resmem_complex_op()(tmp, n);
    double* dot_device = nullptr;
    resmem_var_op()(dot_device, 1);
    // The inner products must be reduced over the pool: every rank then takes the same
    // branch and the same number of Lanczos steps, which is required because hPsi does
    // pool collectives internally.  A purely local dot made the ranks disagree and hung
    // the run as soon as more than one rank was used.
    std::function<double(const std::complex<double>*, const std::complex<double>*)> dot_real = [&](const std::complex<double>* a, const std::complex<double>* b) -> double {
        container::kernels::blas_dot<double, ct_Device>()(2 * nval, (const double*)a, inc, (const double*)b, inc,
                                                          dot_device);
        double value = 0.0;
        syncmem_var_d2h_op()(&value, dot_device, 1);
#ifdef __MPI
        Parallel_Reduce::reduce_pool(value);
#endif
        return value;
    };
    std::function<void(double, const std::complex<double>*, std::complex<double>*)> axpy = [&](const double alpha, const std::complex<double>* x, std::complex<double>* y) {
        const std::complex<double> al(alpha, 0.0);
        container::kernels::blas_axpy<std::complex<double>, ct_Device>()(n, &al, x, inc, y, inc);
    };
    std::function<void(double, std::complex<double>*)> scal = [&](const double alpha, std::complex<double>* x) {
        const std::complex<double> al(alpha, 0.0);
        container::kernels::blas_scal<std::complex<double>, ct_Device>()(n, &al, x, inc);
    };
    std::function<void(const std::complex<double>*, std::complex<double>*)> copy = [&](const std::complex<double>* src, std::complex<double>* dst) {
        container::kernels::blas_copy<std::complex<double>, ct_Device>()(n, src, inc, dst, inc);
    };

    const double shift = emin + emax;
    const double width = emax - emin;
    std::function<void(const std::complex<double>*, std::complex<double>*)> apply_scaled = [&](const std::complex<double>* in, std::complex<double>* out) {
        apply_H(const_cast<std::complex<double>*>(in), out, 1);
        axpy(-0.5 * shift, in, out);
        scal(2.0 / width, out);
    };

    std::vector<std::complex<double>> host(n);
    syncmem_complex_d2h_op()(host.data(), start, n);
    syncmem_complex_h2d_op()(v1, host.data(), n); // T_0 v = v
    const double norm0 = std::sqrt(std::max(dot_real(v1, v1), 1.0e-300));
    if (m == 1)
    {
        apply_scaled(v1, v2);
        const double g = std::sqrt(std::max(dot_real(v2, v2), 0.0)) / norm0;
        delmem_var_op()(dot_device);
        delmem_complex_op()(tmp);
        delmem_complex_op()(v2);
        delmem_complex_op()(v1);
        return g;
    }
    apply_scaled(v1, v2); // T_1
    std::complex<double>* vprev = v1;
    std::complex<double>* vcur = v2;
    std::complex<double>* vnext = tmp;
    for (int k = 2; k <= m; ++k)
    {
        apply_scaled(vcur, vnext);
        scal(2.0, vnext);
        axpy(-1.0, vprev, vnext);
        std::complex<double>* swap = vprev;
        vprev = vcur;
        vcur = vnext;
        vnext = swap;
    }
    const double g = std::sqrt(std::max(dot_real(vcur, vcur), 0.0)) / norm0;
    delmem_var_op()(dot_device);
    delmem_complex_op()(tmp);
    delmem_complex_op()(v2);
    delmem_complex_op()(v1);
    return g;
}

template double chebyshev_growth_check<base_device::DEVICE_CPU>(
        const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
        const int n,
        const int m,
        const double emin,
        const double emax,
        const std::complex<double>* start,
        const int nvalid);
#if ((defined __CUDA) || (defined __ROCM))
template double chebyshev_growth_check<base_device::DEVICE_GPU>(
        const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
        const int n,
        const int m,
        const double emin,
        const double emax,
        const std::complex<double>* start,
        const int nvalid);


#endif

} // namespace ModuleIO

namespace ModuleIO
{

template <typename Device>
double random_chebyshev_growth_check(
    const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
    const int n, const int nvalid, const int order, const double emin, const double emax,
    const int pool_rank, const unsigned probe_seed)
{
    const unsigned seed = 0x5EED0000u + probe_seed + 0x9E3779B9u * static_cast<unsigned>(pool_rank);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> uniform(-0.5, 0.5);
    std::vector<std::complex<double>> host(n, 0.0);
    for (int i = 0; i < nvalid; ++i)
    {
        const double real = uniform(rng);
        const double imag = uniform(rng);
        host[i] = std::complex<double>(real, imag);
    }
    std::complex<double>* probe = nullptr;
    base_device::memory::resize_memory_op<std::complex<double>, Device>()(probe, n);
    base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>()(
        probe, host.data(), n);
    const double growth = chebyshev_growth_check<Device>(apply_H, n, order, emin, emax, probe, nvalid);
    base_device::memory::delete_memory_op<std::complex<double>, Device>()(probe);
    return growth;
}

template double random_chebyshev_growth_check<base_device::DEVICE_CPU>(
    const std::function<void(std::complex<double>*, std::complex<double>*, const int)>&,
    const int, const int, const int, const double, const double, const int, const unsigned);
#if defined(__CUDA) || defined(__ROCM)
template double random_chebyshev_growth_check<base_device::DEVICE_GPU>(
    const std::function<void(std::complex<double>*, std::complex<double>*, const int)>&,
    const int, const int, const int, const double, const double, const int, const unsigned);
#endif

NonlocalBounds nonlocal_operator_bounds(const std::complex<double>* vkb,
                                        const int lda,
                                        const int npw,
                                        const int nkb,
                                        const double* deeq,
                                        const int nb2,
                                        const int nb3,
                                        const int nb4,
                                        const int nspin,
                                        const int ntype,
                                        const int* na,
                                        const int* nh)
{
    NonlocalBounds out;
    if (vkb == nullptr || deeq == nullptr || nkb <= 0 || npw <= 0)
    {
        return out;
    }
    const int m = nkb;

    // ---- Gram matrix S = <beta_i|beta_j> over the pool ------------------------
    std::vector<double> gram(static_cast<size_t>(2) * m * m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        for (int j = i; j < m; ++j)
        {
            double re = 0.0;
            double im = 0.0;
            for (int g = 0; g < npw; ++g)
            {
                const std::complex<double> bi = vkb[static_cast<size_t>(i) * lda + g];
                const std::complex<double> bj = vkb[static_cast<size_t>(j) * lda + g];
                re += bi.real() * bj.real() + bi.imag() * bj.imag();
                im += bi.real() * bj.imag() - bi.imag() * bj.real();
            }
            gram[static_cast<size_t>(2) * (i * m + j)] = re;
            gram[static_cast<size_t>(2) * (i * m + j) + 1] = im;
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(gram.data(), static_cast<int>(gram.size()));
#endif
    std::vector<std::complex<double>> s_mat(static_cast<size_t>(m) * m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        for (int j = i; j < m; ++j)
        {
            const double re = gram[static_cast<size_t>(2) * (i * m + j)];
            const double im = gram[static_cast<size_t>(2) * (i * m + j) + 1];
            s_mat[i * m + j] = std::complex<double>(re, im);
            s_mat[j * m + i] = std::complex<double>(re, -im);
        }
    }

    // ---- global D matrix, per spin -------------------------------------------
    // deeq is laid out as deeq[spin][atom][ih][jh]; the extremes are the union over
    // the spins, so the bracket does not depend on which spin is being diagonalised.
    std::function<std::vector<double>(int)> build_d = [&](const int spin) {
        std::vector<double> d(static_cast<size_t>(m) * m, 0.0);
        int beta_offset = 0;
        int atom_offset = 0;
        for (int it = 0; it < ntype; ++it)
        {
            const int nproj = nh[it];
            for (int ia = 0; ia < na[it]; ++ia)
            {
                const int iat = atom_offset + ia;
                for (int ih = 0; ih < nproj; ++ih)
                {
                    for (int jh = 0; jh < nproj; ++jh)
                    {
                        const size_t idx = static_cast<size_t>(spin) * nb2 * nb3 * nb4
                                           + static_cast<size_t>(iat) * nb3 * nb4 + static_cast<size_t>(ih) * nb4 + jh;
                        const int bi = beta_offset + ia * nproj + ih;
                        const int bj = beta_offset + ia * nproj + jh;
                        if (bi < m && bj < m)
                        {
                            d[bi * m + bj] = deeq[idx];
                        }
                    }
                }
            }
            beta_offset += na[it] * nproj;
            atom_offset += na[it];
        }
        return d;
    };

    double lo_all = 0.0;
    double hi_all = 0.0;
    for (int spin = 0; spin < std::max(nspin, 1); ++spin)
    {
    const std::vector<double> d_mat = build_d(spin);
    // ---- eigenvalues of M = S^{1/2} D S^{1/2} --------------------------------
    // The symmetric square root of the (positive semidefinite) Gram matrix is taken
    // with a Jacobi decomposition; D enters with its own signs, because they decide
    // whether the nonlocal operator is attractive or repulsive.  Using |D| here would
    // lose that information and is only enough for a norm bound.
    const HermEig eig_s = hermitian_eigen(s_mat, m);
    std::vector<std::complex<double>> sqrt_s(static_cast<size_t>(m) * m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            std::complex<double> acc = 0.0;
            for (int k = 0; k < m; ++k)
            {
                acc += eig_s.vectors[i * m + k] * std::sqrt(std::max(eig_s.values[k], 0.0))
                       * std::conj(eig_s.vectors[j * m + k]);
            }
            sqrt_s[i * m + j] = acc;
        }
    }
    std::vector<std::complex<double>> tmp(static_cast<size_t>(m) * m, 0.0);
    std::vector<std::complex<double>> mm(static_cast<size_t>(m) * m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            std::complex<double> acc = 0.0;
            for (int k = 0; k < m; ++k)
            {
                acc += sqrt_s[i * m + k] * d_mat[k * m + j];
            }
            tmp[i * m + j] = acc;
        }
    }
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            std::complex<double> acc = 0.0;
            for (int k = 0; k < m; ++k)
            {
                acc += tmp[i * m + k] * sqrt_s[k * m + j];
            }
            mm[i * m + j] = acc;
        }
    }
    for (int i = 0; i < m; ++i)
    {
        for (int j = i + 1; j < m; ++j)
        {
            const std::complex<double> v = 0.5 * (mm[i * m + j] + std::conj(mm[j * m + i]));
            mm[i * m + j] = v;
            mm[j * m + i] = std::conj(v);
        }
    }
    const HermEig eig_m = hermitian_eigen(mm, m);
    // The operator is V_NL = B D B^dagger with the D that ABACUS stores (it is the
    // same sign as in the UPF file), so its extreme eigenvalues are those of M, plus 0
    // for the directions the projectors do not cover.
    lo_all = std::min(lo_all, std::min(0.0, eig_m.values.front()));
    hi_all = std::max(hi_all, std::max(0.0, eig_m.values.back()));
    } // spin
    out.lo = lo_all;
    out.hi = hi_all;
    out.ok = true;
    return out;
}

} // namespace ModuleIO
