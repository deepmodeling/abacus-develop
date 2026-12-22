#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

extern "C" void dposv_(const char*, const int*, const int*, double*, const int*,
                       double*, const int*, int*);

namespace rirs
{
// Column-major local grid x AO. The same periodic AO samples define both
// the product Gram matrix and the two legs of each streamed coefficient.
class Fit
{
    using Array = std::vector<double>;
    int n, p, m;
    Array phi, rhs;

  public:
    Fit(int points, int aux, Array samples)
        : n(points), p(aux), m(0), phi(std::move(samples))
    {
        if (n <= 0 || p <= 0 || phi.empty() || phi.size()%n)
            throw std::invalid_argument("invalid local fit shape");
        m = phi.size()/n;
        rhs.resize(size_t(n)*p);
    }

    // Native directed C[P,i,j] is row-major. The reverse AO order gives
    // the same product even for coincident centers (native stores half).
    void add(int a, int na, int b, int nb, const double* c)
    {
        if (a < 0 || b < 0 || na <= 0 || nb <= 0 || a > m-na || b > m-nb || !c)
            throw std::invalid_argument("AO block outside local sphere");
        for (int q=0; q<p; ++q)
            for (int i=0; i<na; ++i)
                for (int j=0; j<nb; ++j)
                {
                    const double v = 2 * *c++;
                    for (int l=0; l<n; ++l)
                        rhs[q*n+l] += v * phi[(a+i)*n+l] * phi[(b+j)*n+l];
                }
    }

    void project(int start, int width, const Array& projected)
    {
        if (projected.size()!=size_t(n)*width*p || start<0 || start+width>m)
            throw std::invalid_argument("RI-RS projection shape");
        for (int q=0;q<p;++q)
            for (int i=0;i<width;++i)
                for (int l=0;l<n;++l)
                    rhs[l+n*q]+=projected[l+n*(i+width*q)]*phi[l+n*(start+i)];
    }

    Array solve() &&
    {
        Array gram(size_t(n)*n), scale(n);
        for (int i=0; i<n; ++i)
        {
            for (int j=0; j<=i; ++j)
            {
                double dot = 0;
                for (int k=0; k<m; ++k)
                    dot += phi[k*n+i]*phi[k*n+j];
                gram[i*n+j] = dot*dot;
            }
            scale[i] = 1/std::max(1e-15, std::sqrt(gram[i*n+i]));
            for (int j=0; j<=i; ++j)
                gram[i*n+j] *= scale[i]*scale[j];
            gram[i*n+i] += 1e-8;
        }
        auto balance = [&]() {
            for (int q=0; q<p; ++q)
                for (int i=0; i<n; ++i) rhs[q*n+i] *= scale[i];
        };
        balance();
        int info = 0;
        dposv_("U", &n, &p, gram.data(), &n, rhs.data(), &n, &info);
        if (info != 0) throw std::runtime_error("RI-RS local Cholesky failed");
        balance();
        return std::move(rhs);
    }
};
} // namespace rirs
