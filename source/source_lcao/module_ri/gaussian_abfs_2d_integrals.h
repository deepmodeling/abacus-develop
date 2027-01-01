#ifndef GAUSSIAN_ABFS_2D_INTEGRALS_H
#define GAUSSIAN_ABFS_2D_INTEGRALS_H

// Integrals of the Coulomb kernel of a slab with Gaussian functions.
// The slab is periodic in the x-y plane and the Coulomb kernel reads
//     v(q_parallel, z) = 2 pi exp(-q_parallel |z|) / q_parallel.
// Its Fourier transform with respect to z is 4 pi / (q_parallel^2 + k_z^2).
// The functions below integrate this kernel over k_z with the z-dependent
// part of a product of two Gaussian functions, which is again a Gaussian
// times a polynomial in z. The results enter the lattice sum over the
// reciprocal vectors of the plane in the long-range part of the
// two-dimensional Ewald method.

#include "source_base/constants.h"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace GaussianAbfs2D
{
namespace detail
{
/// exp(-t^2) exp(z^2) erfc(z), evaluated without overflow. The factors
/// exp(z^2) and erfc(z) separately overflow / underflow for large z, where
/// their product is of order 1 / z. For z < -26, erfc(z) is 2 and the
/// exponent z^2 - t^2 stays finite for the arguments used by i2.
inline double gaussian_scaled_erfc(const double z, const double t)
{
    const double prefactor = std::exp(-t * t);
    if (z > 26.0)
    {
        const double z_sq = z * z;
        const double asymptotic = (1.0 - 0.5 / z_sq + 0.75 / (z_sq * z_sq))
                                  / (std::sqrt(ModuleBase::PI) * z);
        return prefactor * asymptotic;
    }
    if (z < -26.0)
    {
        return 2.0 * std::exp(z * z - t * t);
    }
    return prefactor * std::exp(z * z) * std::erfc(z);
}

/// Terms of exp(x^2) [exp(q a) erfc(x + t) +/- exp(-q a) erfc(x - t)]
/// with x = sqrt(beta) q and t = a / (2 sqrt(beta)). Since
/// (x +/- t)^2 - t^2 = x^2 +/- q a, each term equals
/// gaussian_scaled_erfc(x +/- t, t).
inline std::array<double, 2> i2_terms(const double q, const double tau_z, const double beta)
{
    const double sqrt_beta = std::sqrt(beta);
    const double x = sqrt_beta * q;
    const double t = std::abs(tau_z) / (2.0 * sqrt_beta);
    return {gaussian_scaled_erfc(x + t, t), gaussian_scaled_erfc(x - t, t)};
}
} // namespace detail

/// Integral over k of exp(-beta k^2) cos(k tau_z) / (q^2 + k^2). At q = 0
/// the limit is used.
inline double i2(const double q, const double tau_z, const double beta)
{
    if (q < 1.0e-12)
    {
        return 0.0;
    }
    if (beta <= 0.0)
    {
        throw std::invalid_argument("Gaussian exponent must be positive");
    }
    const std::array<double, 2> terms = detail::i2_terms(q, tau_z, beta);
    return ModuleBase::PI / (2.0 * q) * (terms[0] + terms[1]);
}

/// Derivative of i2 with respect to tau_z.
inline double di2_dtau(const double q, const double tau_z, const double beta)
{
    if (q < 1.0e-12)
    {
        // Limit q -> 0 of sgn(tau_z) d i2 / d|tau_z|. erf is odd, so the
        // result also vanishes at tau_z = 0.
        return -ModuleBase::PI * std::erf(tau_z / (2.0 * std::sqrt(beta)));
    }
    if (std::abs(tau_z) < 1.0e-14)
    {
        return 0.0;
    }
    if (beta <= 0.0)
    {
        throw std::invalid_argument("Gaussian exponent must be positive");
    }

    const std::array<double, 2> terms = detail::i2_terms(q, tau_z, beta);
    const double derivative_a = 0.5 * ModuleBase::PI * (terms[0] - terms[1]);
    return tau_z < 0.0 ? -derivative_a : derivative_a;
}

/// Kernel integrated with the l = 1 Gaussian in the real Ylm order
/// (m = 0, cos, sin).
inline std::complex<double> coulomb_l1(const int m,
                                       const double qx,
                                       const double qy,
                                       const double tau_z,
                                       const double beta)
{
    const double q = std::hypot(qx, qy);
    const double coefficient = std::sqrt(3.0 / (4.0 * ModuleBase::PI));
    if (m == 0)
    {
        return std::complex<double>(0.0, -coefficient * di2_dtau(q, tau_z, beta));
    }
    if (m == 1)
    {
        return -coefficient * qx * i2(q, tau_z, beta);
    }
    if (m == 2)
    {
        return -coefficient * qy * i2(q, tau_z, beta);
    }
    return 0.0;
}

namespace detail
{
inline double factorial(const int n)
{
    if (n < 0)
    {
        throw std::invalid_argument("factorial argument must be non-negative");
    }
    return std::tgamma(static_cast<double>(n + 1));
}

inline double physicists_hermite(const int degree, const double x)
{
    if (degree < 0)
    {
        throw std::invalid_argument("Hermite degree must be non-negative");
    }
    if (degree == 0)
    {
        return 1.0;
    }
    if (degree == 1)
    {
        return 2.0 * x;
    }
    double hm2 = 1.0;
    double hm1 = 2.0 * x;
    for (int n = 2; n <= degree; ++n)
    {
        const double h = 2.0 * x * hm1 - 2.0 * static_cast<double>(n - 1) * hm2;
        hm2 = hm1;
        hm1 = h;
    }
    return hm1;
}

inline std::complex<double> i_power(const int degree)
{
    switch ((degree % 4 + 4) % 4)
    {
    case 0:
        return {1.0, 0.0};
    case 1:
        return {0.0, 1.0};
    case 2:
        return {-1.0, 0.0};
    default:
        return {0.0, -1.0};
    }
}

/// Integral over k of exp(-beta k^2) k^degree exp(i k tau_z).
inline std::complex<double> gaussian_fourier_moment(const int degree, const double tau_z, const double beta)
{
    if (beta <= 0.0)
    {
        throw std::invalid_argument("Gaussian exponent must be positive");
    }
    const double scaled_tau = tau_z / std::sqrt(beta);
    const double radial_prefactor = std::pow(beta, -0.5 * static_cast<double>(degree + 1));
    const double fourier_prefactor = std::sqrt(ModuleBase::PI) / std::pow(2.0, degree);
    return radial_prefactor * fourier_prefactor * physicists_hermite(degree, 0.5 * scaled_tau)
           * std::exp(-0.25 * scaled_tau * scaled_tau) * i_power(degree);
}

/// Coefficients of the complex solid harmonic Y_L^m (x, y, z) restricted to
/// the x-y plane, as a polynomial in z of degree 0 ... l.
inline std::vector<std::complex<double>> complex_solid_harmonic_coefficients(const int l,
                                                                             const int m,
                                                                             const double qx,
                                                                             const double qy)
{
    if (l < 0 || m < 0 || m > l)
    {
        throw std::invalid_argument("invalid solid-harmonic indices");
    }
    std::vector<std::complex<double>> coefficients(static_cast<std::size_t>(l + 1),
                                                   std::complex<double>(0.0, 0.0));
    const double normalization
        = std::sqrt(static_cast<double>(2 * l + 1) / (4.0 * ModuleBase::PI) * factorial(l - m) / factorial(l + m));
    const double condon_shortley = (m % 2 == 0) ? 1.0 : -1.0;
    const std::complex<double> angular_prefactor
        = normalization * condon_shortley * std::pow(std::complex<double>(qx, qy), m);
    const double q_sq = qx * qx + qy * qy;
    for (int k = 0; k <= l / 2; ++k)
    {
        const int z_degree = l - 2 * k - m;
        if (z_degree < 0)
        {
            continue;
        }
        const double legendre_derivative = ((k % 2 == 0) ? 1.0 : -1.0) * factorial(2 * l - 2 * k)
                                           / (std::pow(2.0, l) * factorial(k) * factorial(l - k)
                                              * factorial(z_degree));
        for (int j = 0; j <= k; ++j)
        {
            const int degree = z_degree + 2 * j;
            const double binomial = factorial(k) / (factorial(j) * factorial(k - j));
            coefficients[static_cast<std::size_t>(degree)]
                += angular_prefactor * legendre_derivative * binomial * std::pow(q_sq, k - j);
        }
    }
    return coefficients;
}

/// As complex_solid_harmonic_coefficients, for the real solid harmonic of
/// the index im in the order m = 0, cos, sin.
inline std::vector<double> real_solid_harmonic_coefficients(const int l,
                                                            const int im,
                                                            const double qx,
                                                            const double qy)
{
    if (im < 0 || im > 2 * l)
    {
        throw std::invalid_argument("invalid real solid-harmonic index");
    }
    const int m = im == 0 ? 0 : (im + 1) / 2;
    const std::vector<std::complex<double>> complex_coefficients
        = complex_solid_harmonic_coefficients(l, m, qx, qy);
    std::vector<double> coefficients(complex_coefficients.size(), 0.0);
    if (im == 0)
    {
        for (std::size_t i = 0; i < coefficients.size(); ++i)
        {
            coefficients[i] = complex_coefficients[i].real();
        }
    }
    else if (im % 2 == 1)
    {
        for (std::size_t i = 0; i < coefficients.size(); ++i)
        {
            coefficients[i] = std::sqrt(2.0) * complex_coefficients[i].real();
        }
    }
    else
    {
        for (std::size_t i = 0; i < coefficients.size(); ++i)
        {
            coefficients[i] = std::sqrt(2.0) * complex_coefficients[i].imag();
        }
    }
    return coefficients;
}
} // namespace detail

/// Integral of the Coulomb kernel with the solid harmonic Y_LM of the
/// in-plane wave vector and the Gaussian of the exponent beta in z. power is
/// the exponent of q_parallel carried by the kernel: -2 for the Coulomb
/// kernel itself and -2 + 2 s for the terms with s powers of k_z^2.
inline std::complex<double> integral_lm(const int l,
                                        const int im,
                                        const double power,
                                        const double qx,
                                        const double qy,
                                        const double tau_z,
                                        const double beta)
{
    if (beta <= 0.0)
    {
        throw std::invalid_argument("Gaussian exponent must be positive");
    }
    const int integer_power = static_cast<int>(std::lround(power));
    if (std::abs(power - static_cast<double>(integer_power)) > 1.0e-12 || integer_power < -2
        || integer_power % 2 != 0)
    {
        throw std::invalid_argument("2D Gaussian kernel power must be an even integer >= -2");
    }

    const double q_sq = qx * qx + qy * qy;
    const double q = std::sqrt(q_sq);
    const std::vector<double> solid = detail::real_solid_harmonic_coefficients(l, im, qx, qy);
    std::vector<std::complex<double>> polynomial(solid.begin(), solid.end());

    if (integer_power == -2)
    {
        // Divide the polynomial by q^2. The remainder of degree 0 and 1 is
        // integrated with i2 and its derivative, which are regular at q = 0.
        std::vector<std::complex<double>> quotient(polynomial.size(), std::complex<double>{});
        for (int degree = static_cast<int>(polynomial.size()) - 1; degree >= 2; --degree)
        {
            const std::complex<double> leading = polynomial[static_cast<std::size_t>(degree)];
            quotient[static_cast<std::size_t>(degree - 2)] += leading;
            polynomial[static_cast<std::size_t>(degree)] = 0.0;
            polynomial[static_cast<std::size_t>(degree - 2)] -= q_sq * leading;
        }
        std::complex<double> result{};
        for (std::size_t degree = 0; degree < quotient.size(); ++degree)
        {
            result += quotient[degree]
                      * detail::gaussian_fourier_moment(static_cast<int>(degree), tau_z, beta);
        }
        result += polynomial[0] * i2(q, tau_z, beta);
        if (polynomial.size() > 1)
        {
            result += polynomial[1] * std::complex<double>(0.0, -di2_dtau(q, tau_z, beta));
        }
        return result;
    }

    const int exponent = integer_power / 2;
    std::vector<std::complex<double>> expanded(polynomial.size() + static_cast<std::size_t>(2 * exponent),
                                               std::complex<double>{});
    for (std::size_t degree = 0; degree < polynomial.size(); ++degree)
    {
        for (int j = 0; j <= exponent; ++j)
        {
            const double binomial
                = detail::factorial(exponent) / (detail::factorial(j) * detail::factorial(exponent - j));
            expanded[degree + static_cast<std::size_t>(2 * j)]
                += polynomial[degree] * binomial * std::pow(q_sq, exponent - j);
        }
    }
    std::complex<double> result{};
    for (std::size_t degree = 0; degree < expanded.size(); ++degree)
    {
        result += expanded[degree]
                  * detail::gaussian_fourier_moment(static_cast<int>(degree), tau_z, beta);
    }
    return result;
}
} // namespace GaussianAbfs2D

#endif
