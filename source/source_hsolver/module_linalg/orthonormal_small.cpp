#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/base/third_party/lapack.h"
#include "source_base/timer.h"
#include "source_hsolver/module_linalg/orthonormal.h"
#include "source_hsolver/module_linalg/overlap_spectrum.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

extern "C" void zgesvd_(const char* jobu,
                         const char* jobvt,
                         const int* m,
                         const int* n,
                         std::complex<double>* a,
                         const int* lda,
                         double* s,
                         std::complex<double>* u,
                         const int* ldu,
                         std::complex<double>* vt,
                         const int* ldvt,
                         std::complex<double>* work,
                         const int* lwork,
                         double* rwork,
                         int* info);

namespace hsolver
{
namespace
{
using Wide = std::complex<double>;

std::vector<Wide> identity(int n)
{
    std::vector<Wide> result(n * n, Wide(0));
    for (int i = 0; i < n; ++i)
    {
        result[i + i * n] = Wide(1);
    }
    return result;
}

void multiply(const std::vector<Wide>& a, const std::vector<Wide>& b, int n, std::vector<Wide>* result)
{
    const Wide one(1);
    const Wide zero(0);
    ModuleBase::gemm_op<Wide, base_device::DEVICE_CPU>()('N', 'N', n, n, n, &one, a.data(), n, b.data(), n, &zero, result->data(), n);
}

bool cholesky(const std::vector<Wide>& g, int n, std::vector<Wide>* c)
{
    ModuleBase::timer::start("Orthonormal", "cholesky");
    *c = g;
    const char upper = 'U';
    const char nonunit = 'N';
    int info = 0;
    ct::lapackConnector::potrf(upper, n, c->data(), n, info);
    if (info == 0)
    {
        ct::lapackConnector::trtri(upper, nonunit, n, c->data(), n, info);
    }
    for (int j = 0; j < n; ++j)
    {
        for (int i = j + 1; i < n; ++i)
        {
            (*c)[i + j * n] = Wide(0);
        }
    }
    ModuleBase::timer::end("Orthonormal", "cholesky");
    return info == 0;
}

bool lowdin(const std::vector<Wide>& g, int n, double floor, std::vector<Wide>* c)
{
    ModuleBase::timer::start("Orthonormal", "lowdin");
    std::vector<Wide> u(g);
    std::vector<double> values(n);
    const char vectors = 'V';
    const char upper = 'U';
    const int lwork = std::max(1, n * n + 2 * n);
    const int lrwork = std::max(1, 1 + 5 * n + 2 * n * n);
    const int liwork = std::max(1, 3 + 5 * n);
    std::vector<Wide> work(lwork);
    std::vector<double> rwork(lrwork);
    std::vector<int> iwork(liwork);
    int info = 0;
    ct::lapackConnector::heevd(vectors,
                               upper,
                               n,
                               u.data(),
                               n,
                               values.data(),
                               work.data(),
                               lwork,
                               rwork.data(),
                               lrwork,
                               iwork.data(),
                               liwork,
                               info);
    std::vector<double> weights;
    const bool valid = info == 0 && overlap_inverse_sqrt(values, 0.0, weights) && values.front() > floor;
    if (valid)
    {
        std::vector<Wide> scaled(u);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                scaled[i + j * n] *= weights[j];
            }
        }
        c->resize(n * n);
        const Wide one(1);
        const Wide zero(0);
        ModuleBase::gemm_op<Wide, base_device::DEVICE_CPU>()('N', 'C', n, n, n, &one, scaled.data(), n, u.data(), n, &zero, c->data(), n);
    }
    ModuleBase::timer::end("Orthonormal", "lowdin");
    return valid;
}

bool newton_schulz(const std::vector<Wide>& g, int n, std::vector<Wide>* c)
{
    ModuleBase::timer::start("Orthonormal", "newton_schulz");
    constexpr double iteration_tol = 1e-12;
    constexpr double max_deviation = 0.1;
    constexpr int max_updates = 5;
    const std::vector<Wide> unit = identity(n);
    double bound = 0.0;
    for (int i = 0; i < n; ++i)
    {
        double sum = 0.0;
        for (int j = 0; j < n; ++j)
        {
            sum += std::abs(g[i + j * n] - unit[i + j * n]);
        }
        bound = std::max(bound, sum);
    }
    bool valid = false;
    *c = unit;
    if (bound <= max_deviation && orth_error(g, n) <= iteration_tol)
    {
        valid = true;
    }
    else if (bound <= max_deviation)
    {
        // With C0 = I, the first update needs no matrix multiplication.
        for (int i = 0; i < n * n; ++i)
        {
            (*c)[i] = 0.5 * (3.0 * unit[i] - g[i]);
        }
        std::vector<Wide> square(n * n);
        std::vector<Wide> residual(n * n);
        for (int iteration = 1; iteration <= max_updates; ++iteration)
        {
            multiply(*c, *c, n, &square);
            multiply(g, square, n, &residual);
            if (orth_error(residual, n) <= iteration_tol)
            {
                valid = true;
                break;
            }
            if (iteration == max_updates)
            {
                break;
            }
            for (int i = 0; i < n * n; ++i)
            {
                residual[i] = 0.5 * (3.0 * unit[i] - residual[i]);
            }
            // The square is no longer needed; reuse its storage without aliasing GEMM inputs.
            multiply(*c, residual, n, &square);
            c->swap(square);
        }
    }
    ModuleBase::timer::end("Orthonormal", "newton_schulz");
    return valid;
}
} // namespace

bool weighted_lowdin(const std::vector<Wide>& gram,
                     const std::vector<double>& occupations,
                     std::vector<Wide>& transform)
{
    const std::size_t count = occupations.size();
    // ZHEEVD uses a signed integer for 1 + 5*n + 2*n*n real workspace entries.
    if (count == 0 || count > 32766 || gram.size() != count * count)
    {
        return false;
    }
    const int n = count;
    double largest = 0.0;
    double smallest = std::numeric_limits<double>::max();
    for (const double weight : occupations)
    {
        if (!std::isfinite(weight) || weight <= 0.0)
        {
            return false;
        }
        largest = std::max(largest, weight);
        smallest = std::min(smallest, weight);
    }
    constexpr double eigenvalue_floor = 1e-12;
    if (!std::isfinite(orth_error(gram, n)) || !lowdin(gram, n, eigenvalue_floor, &transform))
    {
        return false;
    }
    if (largest - smallest <= 16.0 * std::numeric_limits<double>::epsilon() * largest)
    {
        return true;
    }

    // Minimize sum_i f_i ||Q_i - C_i||_S^2 with Q = C G^(-1/2) U V^H.
    // Take the polar factor of G^(1/2) F directly. Forming F G F instead
    // would square the condition number for small fractional occupations.
    const int size = n * n;
    std::vector<Wide> polar(size);
    multiply(gram, transform, n, &polar);
    for (int j = 0; j < n; ++j)
    {
        const double scale = occupations[j] / largest;
        for (int i = 0; i < n; ++i)
        {
            polar[i + j * n] *= scale;
        }
    }
    const char all = 'A';
    std::vector<Wide> u(size);
    std::vector<Wide> vh(size);
    std::vector<double> sigma(n);
    std::vector<double> rwork(5 * n);
    Wide query;
    int lwork = -1;
    int info = 0;
    zgesvd_(&all, &all, &n, &n, polar.data(), &n, sigma.data(), u.data(), &n, vh.data(), &n,
            &query, &lwork, rwork.data(), &info);
    if (info != 0 || !(query.real() >= 1.0 && query.real() <= std::numeric_limits<int>::max()))
    {
        return false;
    }
    lwork = static_cast<int>(query.real());
    std::vector<Wide> work(lwork);
    zgesvd_(&all, &all, &n, &n, polar.data(), &n, sigma.data(), u.data(), &n, vh.data(), &n,
            work.data(), &lwork, rwork.data(), &info);
    if (info != 0 || !(sigma.back() > 0.0) || !std::isfinite(sigma.front()))
    {
        return false;
    }
    multiply(u, vh, n, &polar);
    multiply(transform, polar, n, &u);
    transform.swap(u);
    return std::isfinite(orth_error(transform, n));
}

const char* orth_method_name(OrthMethod method)
{
    switch (method)
    {
    case OrthMethod::cholesky:
        return "cholesky";
    case OrthMethod::lowdin:
        return "lowdin";
    case OrthMethod::newton_schulz:
        return "newton_schulz";
    default:
        return "none";
    }
}

OrthMethod parse_orth_method(const std::string& name)
{
    for (OrthMethod method: {OrthMethod::none, OrthMethod::cholesky, OrthMethod::lowdin, OrthMethod::newton_schulz})
    {
        if (name == orth_method_name(method))
        {
            return method;
        }
    }
    throw std::invalid_argument("Unsupported orthonormalization method: " + name);
}

const char* orth_failure_name(OrthFailure failure)
{
    switch (failure)
    {
    case OrthFailure::nonfinite_gram:
        return "nonfinite Gram matrix";
    case OrthFailure::nonfinite_norm:
        return "nonfinite orbital norm";
    case OrthFailure::nonpositive_norm:
        return "nonpositive orbital norm";
    case OrthFailure::factorization_failed:
        return "factorization/iteration failed";
    case OrthFailure::invalid_candidate:
        return "nonfinite or zero-norm candidate";
    case OrthFailure::no_improvement:
        return "candidate did not improve orthogonality";
    case OrthFailure::tolerance_not_met:
        return "orthogonality tolerance not met";
    default:
        return "none";
    }
}

bool orth_transform(const std::vector<Wide>& g, int n, OrthMethod method, std::vector<Wide>* c)
{
    ModuleBase::timer::start("Orthonormal", "orth_transform");
    bool valid = false;
    switch (method)
    {
    case OrthMethod::cholesky:
        valid = cholesky(g, n, c);
        break;
    case OrthMethod::lowdin:
        valid = lowdin(g, n, 0.0, c);
        break;
    case OrthMethod::newton_schulz:
        valid = newton_schulz(g, n, c);
        break;
    default:
        valid = false;
    }
    for (const Wide& value: *c)
    {
        valid = valid && std::isfinite(std::abs(value));
    }
    ModuleBase::timer::end("Orthonormal", "orth_transform");
    return valid;
}
} // namespace hsolver
