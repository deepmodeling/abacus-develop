#ifndef STO_DOS_LANCZOS_H
#define STO_DOS_LANCZOS_H

// Internal positive spectral measure for the stochastic DOS.
// Physical H is in Ry; energy and density output use eV.
#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>
#include <utility>

// Standard LAPACK tridiagonal eigensolver, using the existing linked
// Fortran ABI. Keep this one declaration local to the DOS implementation.
extern "C" void dstev_(const char* jobz, const int* n, double* d, double* e,
                       double* z, const int* ldz, double* work, int* info);

namespace Sto_DOS_Lanczos
{
struct Spectrum
{
    std::vector<double> energies;
    std::vector<long double> weights;

    void append(const Spectrum& from)
    {
        energies.insert(energies.end(), from.energies.begin(), from.energies.end());
        weights.insert(weights.end(), from.weights.begin(), from.weights.end());
    }

    double density(double energy, double sigma) const
    {
        long double density = 0;
        const long double sigma_ev = sigma;
        for (size_t i = 0; i < energies.size(); ++i)
        {
            if (weights[i] == 0) { continue; }
            const long double x = (static_cast<long double>(energy) - energies[i]) / sigma_ev;
            density += weights[i] * std::exp(-0.5L * x * x)
                       / (std::sqrt(static_cast<long double>(ModuleBase::TWO_PI)) * sigma_ev);
        }
        return static_cast<double>(density);
    }

    long double integral(double lower, double upper, double sigma) const
    {
        const long double scale = std::sqrt(2.L);
        const long double sigma_ev = sigma;
        long double integral = 0;
        for (size_t i = 0; i < energies.size(); ++i)
        {
            if (weights[i] == 0) { continue; }
            const long double a = ((static_cast<long double>(lower) - energies[i]) / sigma_ev) / scale;
            const long double width = (static_cast<long double>(upper) - lower) / sigma_ev / scale;
            const long double mid = a + width / 2;
            long double probability;
            // In a narrow standardized interval, subtracting two CDF
            // values can erase an actual nonzero area. The midpoint error
            // is O(width^2 (1+|mid|)^2); below the FP scale use the density
            // integral directly. There is no cutoff on user sigma or de.
            if (std::abs(width) * (1 + std::abs(mid)) <= std::sqrt(std::numeric_limits<long double>::epsilon()))
            {
                probability = width * std::exp(-mid * mid) / std::sqrt(static_cast<long double>(ModuleBase::PI));
            }
            else
            {
                const long double b = ((static_cast<long double>(upper) - energies[i]) / sigma_ev) / scale;
                // erf is accurate near zero; erfc avoids subtracting
                // nearly equal values close to one in the same-sign tails.
                probability = 0.5L * (a >= 1 ? std::erfc(a) - std::erfc(b)
                                             : b <= -1 ? std::erfc(-b) - std::erfc(-a)
                                                       : std::erf(b) - std::erf(a));
            }
            integral += weights[i] * probability;
        }
        return integral;
    }

    long double total_weight() const
    {
        long double sum = 0;
        for (const long double weight : weights) { sum += weight; }
        return sum;
    }

    long double first_moment() const
    {
        long double sum = 0;
        for (size_t i = 0; i < energies.size(); ++i) { sum += weights[i] * energies[i]; }
        return sum;
    }
};

inline long double single_order_bound(long double variation_ry, double sigma)
{
    if (variation_ry == 0) { return 0; }
    const long double sigma_ev = sigma;
    return variation_ry * ModuleBase::Ry_to_eV / sigma_ev / sigma_ev
           / std::sqrt(ModuleBase::TWO_PI * std::exp(1.));
}

struct DOSMeasure
{
    Spectrum spectrum;
    Spectrum previous;
    long double mass = 0;
    double first_residual = 0; // Physical spectral standard deviation in Ry.
    int steps = 0;

    double error(double energy, double sigma, double density) const
    {
        if (steps > 1)
        {
            return std::abs(density - previous.density(energy, sigma));
        }
        // Gaussian Lipschitz bound times actual spectral standard deviation.
        return static_cast<double>(single_order_bound(std::abs(mass) * first_residual, sigma));
    }
};

inline Spectrum jacobi_spectrum(const std::vector<double>& alpha, const std::vector<double>& beta, int n, long double mass)
{
    Spectrum result;
    if (n == 0) { return result; }
    result.energies.resize(n);
    result.weights.resize(n);
    if (n == 1)
    {
        result.energies[0] = alpha[0] * ModuleBase::Ry_to_eV;
        result.weights[0] = mass;
        return result;
    }
    // The Krylov projection is tridiagonal; use LAPACK's corresponding
    // eigensolver rather than forming a dense matrix for every orbital.
    result.energies.assign(alpha.begin(), alpha.begin() + n);
    std::vector<double> off_diagonal(beta.begin(), beta.begin() + n - 1);
    std::vector<double> matrix(static_cast<size_t>(n) * n);
    std::vector<double> work(static_cast<size_t>(2) * n - 2);
    const char vectors = 'V';
    int info = 0;
    dstev_(&vectors, &n, result.energies.data(), off_diagonal.data(), matrix.data(), &n, work.data(), &info);
    if (info != 0) { ModuleBase::WARNING_QUIT("Sto_DOS", "Lanczos spectral diagonalization failed."); }
    for (int i = 0; i < n; ++i)
    {
        const double first = matrix[static_cast<size_t>(i) * n];
        result.energies[i] *= ModuleBase::Ry_to_eV;
        result.weights[i] = mass * first * first;
    }
    return result;
}

// Independent Lanczos chains for a batch of original stochastic orbitals.
// Batch boundaries affect only the work arrays and H calls, not a chain's
// moments, order or weights. Dot returns the physical pool products for each
// column in one reduction.
template <typename Apply, typename Dot>
std::vector<DOSMeasure> calculate_batch(std::vector<std::complex<double>> q, size_t stride, int columns,
                                       int order, double kweight, Apply apply, Dot dot)
{
    using Complex = std::complex<double>;
    std::vector<DOSMeasure> results(columns);
    if (columns == 0 || kweight == 0) { return results; }
    std::vector<double> norms(columns), products(columns), last(columns, 0);
    std::vector<std::vector<double>> alpha(columns), beta(columns);
    std::vector<bool> active(columns, false);
    dot(q, q, norms, false);
    for (int col = 0; col < columns; ++col)
    {
        if (norms[col] == 0) { continue; }
        results[col].mass = static_cast<long double>(norms[col]) * kweight;
        const double inverse_norm = 1 / std::sqrt(norms[col]);
        const size_t offset = static_cast<size_t>(col) * stride;
        for (size_t i = 0; i < stride; ++i) { q[offset + i] *= inverse_norm; }
        alpha[col].reserve(order);
        beta[col].reserve(order);
        active[col] = true;
    }
    std::vector<Complex> previous(q.size()), work(q.size());
    for (int j = 0; j < order && std::any_of(active.begin(), active.end(), [](bool a) { return a; }); ++j)
    {
        apply(q, work);
        // Use the actual floating-point norm, not an assumption that
        // the normalized column has norm exactly one. Pack both inner
        // products in one pool reduction.
        dot(q, work, products, true);
        for (int col = 0; col < columns; ++col)
        {
            if (!active[col]) { continue; }
            const double a = products[col] / products[columns + col];
            alpha[col].push_back(a);
            const size_t offset = static_cast<size_t>(col) * stride;
            for (size_t i = offset; i < offset + stride; ++i) { work[i] -= a * q[i] + last[col] * previous[i]; }
        }
        dot(work, work, products, false);
        for (int col = 0; col < columns; ++col)
        {
            if (!active[col]) { continue; }
            const double b = std::sqrt(products[col]);
            beta[col].push_back(b);
            if (j == 0) { results[col].first_residual = b; }
            const double a = alpha[col].back();
            // Numerical breakdown at the roundoff of the physical H action.
            // This is not a user-input or energy-width threshold.
            const double roundoff = std::numeric_limits<double>::epsilon() * (j + 1)
                                    * std::hypot(std::hypot(a, last[col]), b);
            if (b <= roundoff || j + 1 == order) { active[col] = false; }
            last[col] = b;
        }
        previous.swap(q);
        q.swap(work);
        for (int col = 0; col < columns; ++col)
        {
            const size_t offset = static_cast<size_t>(col) * stride;
            if (active[col])
            {
                for (size_t i = offset; i < offset + stride; ++i) { q[i] /= last[col]; }
            }
            else
            {
                // A completed column does not enter a later chain.
                std::fill(q.begin() + offset, q.begin() + offset + stride, Complex{});
            }
        }
    }
    for (int col = 0; col < columns; ++col)
    {
        DOSMeasure& result = results[col];
        result.steps = static_cast<int>(alpha[col].size());
        result.spectrum = jacobi_spectrum(alpha[col], beta[col], result.steps, result.mass);
        if (order > 1 && result.steps > 0)
        {
            // A chain that has terminated already has the same measure
            // at both requested orders. Do not compare to a fictitious
            // effective order below that actual invariant subspace.
            if (result.steps < order) { result.previous = result.spectrum; }
            else { result.previous = jacobi_spectrum(alpha[col], beta[col], order - 1, result.mass); }
        }
    }
    return results;
}

} // namespace Sto_DOS_Lanczos

#endif
