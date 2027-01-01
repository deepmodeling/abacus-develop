#ifndef MODULE_BASE_YLM_REFERENCE_H
#define MODULE_BASE_YLM_REFERENCE_H
#include <cmath>
#include <complex>
namespace
{
namespace ylm_ref
{
constexpr long double pi = 3.141592653589793238462643383279502884L;
constexpr int row[6] = {0, 0, 0, 1, 1, 2};
constexpr int col[6] = {0, 1, 2, 1, 2, 2};

long double factorial(int n)
{
    long double result = 1;
    for (int k = 2; k <= n; ++k)
    {
        result *= k;
    }
    return result;
}

//! Derivative of Re or Im [(x+iy)^m z^n], with a and b negative for absent derivatives.
long double azimuth(
    const double *q,
    int m,
    int n,
    bool sine,
    int a,
    int b)
{
    typedef std::complex<long double> Complex;
    Complex scale(1, 0);
    for (int i : {a, b})
    {
        if (i == 2)
        {
            scale *= n;
            --n;
        }
        else if (i >= 0)
        {
            scale *= i == 0 ? Complex(m, 0) : Complex(0, m);
            --m;
        }
    }
    if (m < 0 || n < 0)
    {
        return 0;
    }
    const Complex polynomial = scale * std::pow(Complex(q[0], q[1]), m) * std::pow(static_cast<long double>(q[2]), n);
    return sine ? polynomial.imag() : polynomial.real();
}

//! Rodrigues' explicit polynomial, differentiated term by term including the angular denominator.
void reference(
    int l,
    int m,
    const double *q,
    bool angular,
    long double *out)
{
    const int k = std::abs(m);
    const long double norm =
        (k % 2 ? -1 : 1) * std::sqrt((k ? 2 : 1) * (2 * l + 1) * factorial(l - k) / (4 * pi * factorial(l + k)));
    long double s = 0;
    for (int i = 0; i < 3; ++i)
    {
        s += static_cast<long double>(q[i]) * q[i];
    }
    for (int j = 0; 2 * j <= l - k; ++j)
    {
        const int n = l - k - 2 * j;
        const long double p = angular ? j - 0.5L * l : j;
        const long double c = norm * (j % 2 ? -1 : 1) * factorial(2 * l - 2 * j) /
                              (std::ldexp(1.0L, l) * factorial(j) * factorial(l - j) * factorial(n));
        const long double radial = c * std::pow(s, p);
        const long double dr = p == 0 ? 0 : 2 * p * c * std::pow(s, p - 1);
        const long double ddr = p == 0 || p == 1 ? 0 : 4 * p * (p - 1) * c * std::pow(s, p - 2);
        const long double v = azimuth(q, k, n, m < 0, -1, -1);
        out[0] += radial * v;
        long double g[3] = {};
        for (int i = 0; i < 3; ++i)
        {
            g[i] = azimuth(q, k, n, m < 0, i, -1);
            out[i + 1] += radial * g[i] + dr * q[i] * v;
        }
        for (int d = 0; d < 6; ++d)
        {
            const int a = row[d];
            const int b = col[d];
            out[4 + d] += radial * azimuth(q, k, n, m < 0, a, b) + dr * (q[a] * g[b] + q[b] * g[a] + (a == b ? v : 0)) +
                          ddr * q[a] * q[b] * v;
        }
    }
}

//! Channel-major values for a batch, with the same positive y convention at zero momentum.
template <typename Real>
void batch(
    int limit,
    int ng,
    const double *g,
    Real *out)
{
    for (int j = 0; j < ng; ++j)
    {
        const double *p = g + 3 * j;
        const double axis[3] = {0, 1, 0};
        const double *q = (p[0] == 0 && p[1] == 0 && p[2] == 0) ? axis : p;
        for (int l = 0; l <= limit; ++l)
        {
            for (int m = -l; m <= l; ++m)
            {
                long double ref[10] = {};
                reference(l, m, q, true, ref);
                const int lm = l * l + 2 * std::abs(m) - (m > 0);
                out[lm * ng + j] = static_cast<Real>(ref[0]);
            }
        }
    }
}
} // namespace ylm_ref
} // namespace
#endif
