#ifndef ABACUS_RIRS_VIRTUAL_SPECTRUM_H
#define ABACUS_RIRS_VIRTUAL_SPECTRUM_H

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_external/lapack_connector.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace rirs
{
namespace bands
{
using Scalar = std::complex<double>;
using Block = std::vector<Scalar>;
using Levels = std::vector<double>;

inline void check_virtual_fit(int ranks, bool fit, bool alpha)
{
    if (ranks > 1 && (fit || alpha))
        throw std::invalid_argument("RIRS_VIRTUAL_FIT and RIRS_VIRTUAL_ALPHA require one rank. "
                                    "Use B or B+ on multiple ranks.");
    if (alpha && !fit)
        throw std::invalid_argument("RIRS_VIRTUAL_ALPHA requires RIRS_VIRTUAL_FIT");
}

// Gamma direct solvers can store NLOCAL columns even when only NBANDS
// eigenvalues and occupations were requested.
inline int physical_bands(const ModuleBase::matrix& ekb, const ModuleBase::matrix& wg, int nk, int columns)
{
    if (nk <= 0 || ekb.nr != nk || wg.nr != nk || ekb.nc <= 0 || ekb.nc != wg.nc || ekb.nc > columns)
        throw std::invalid_argument("inconsistent RI-RS virtual band dimensions");
    return ekb.nc;
}

inline int occupied(const Levels& weights, double full)
{
    constexpr double tail = 1.e-6;
    int count = 0;
    for (size_t i = 0; i < weights.size(); ++i)
    {
        const double fraction = weights[i] / full;
        if (std::abs(fraction) <= tail) continue;
        if (!std::isfinite(fraction) || std::abs(fraction - 1.) > tail)
            throw std::invalid_argument("partially occupied bands (metal or excessive smearing): "
                                        "virtual projection requires occupations within 1e-6 of empty or full");
        if (i != size_t(count)) throw std::invalid_argument("noncontiguous occupied bands");
        ++count;
    }
    if (!count || size_t(count) == weights.size())
        throw std::invalid_argument("virtual bands require both occupied and empty states");
    return count;
}

// An approximate exchange can already split a symmetry multiplet. Extend the
// window over adjacent gaps below 10 meV, without modifying the eigenvalues.
inline int window(const Levels& levels, int requested)
{
    const int available = levels.size();
    int n = std::min(requested, available);
    if (n < 1) throw std::invalid_argument("empty RI-RS virtual window");
    while (n < available && (levels[n] - levels[n - 1]) * ModuleBase::Ry_to_eV < .01) ++n;
    return n;
}

// A row of g is the whitened integral of psi_i * conj(psi_a) against
// the auxiliary potential at q = k_a - k_i. g g^H is in (a,b) order.
inline Block exchange(const Block& g, int no, int nv, int p, double weight)
{
    Block k(size_t(nv) * nv);
    const size_t rows = size_t(no) * nv;
    if (g.size() != rows * p) throw std::invalid_argument("inconsistent RI-V pair dimensions");
    for (int b = 0; b < nv; ++b)
        for (int a = 0; a <= b; ++a)
        {
            Scalar sum = 0.;
            for (int j = 0; j < p; ++j)
            {
                const Scalar* left = g.data() + rows * j + size_t(a) * no;
                const Scalar* right = g.data() + rows * j + size_t(b) * no;
                for (int i = 0; i < no; ++i) sum += left[i] * std::conj(right[i]);
            }
            k[a + size_t(b) * nv] = -2. * weight * sum; // Hartree -> Ry
            k[b + size_t(a) * nv] = std::conj(k[a + size_t(b) * nv]);
        }
    return k;
}

inline Levels spectrum(const Levels& empty, const Block& old_k, const Block& new_k, int n, double alpha)
{
    const int ld = empty.size();
    if (n <= 0 || n > ld || old_k.size() != size_t(ld) * ld || new_k.size() != old_k.size())
        throw std::invalid_argument("inconsistent RI-RS virtual window");
    Block h(size_t(n) * n);
    for (int b = 0; b < n; ++b)
        for (int a = 0; a <= b; ++a)
        {
            const size_t ab = a + size_t(b) * ld;
            const size_t ba = b + size_t(a) * ld;
            const Scalar shift = .5 * alpha * (new_k[ab] - old_k[ab] + std::conj(new_k[ba] - old_k[ba]));
            h[a + size_t(b) * n] = shift;
            if (a == b) h[a + size_t(b) * n] += empty[a];
        }
    const char values = 'N';
    const char upper = 'U';
    const int lwork = 64 * n;
    Block work(lwork);
    Levels real(3 * n);
    Levels e(n);
    int info = 0;
    zheev_(&values, &upper, &n, h.data(), &n, e.data(), work.data(), &lwork, real.data(), &info);
    if (info != 0) throw std::runtime_error("RI-RS virtual eigensolve failed");
    for (double value : e)
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite RI-RS virtual energy");
    return e;
}
}
}
#endif
