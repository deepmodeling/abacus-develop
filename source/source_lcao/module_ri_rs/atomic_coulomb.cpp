#include "atomic_grid.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_basis/module_nao/real_gaunt_table.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace rirs
{
namespace atomic
{
namespace
{
using Columns = std::vector<Row>;

// Columns contain r sqrt(dr) times the radial function. Diagonalizing the
// small Gram matrix gives orthonormal radial modes without forming an nr^2 kernel.
Columns modes(const Columns& columns, int keep)
{
    const int n = dimension(columns.size());
    if (!n) return {};
    const int nr = dimension(columns.front().size());
    Row metric(size_t(n) * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i <= j; ++i)
            metric[i + n*j] = std::inner_product(columns[i].begin(), columns[i].end(), columns[j].begin(), 0.);
    Row eigen(n);
    constexpr int block_size = 32; // DSYEV workspace for blocked tridiagonalization.
    const int lwork = (block_size + 2) * n;
    Row work(lwork);
    int info = 0;
    dsyev_("V", "U", &n, metric.data(), &n, eigen.data(), work.data(), &lwork, &info);
    if (info) throw std::runtime_error("RI-RS radial eigensystem");
    Columns radial;
    constexpr double relative_floor = 1.e-12; // Discard numerically dependent products.
    for (int k = n - 1; k >= 0 && k >= n - keep && eigen[k] > eigen.back()*relative_floor; --k)
    {
        Row f(nr);
        for (int j = 0; j < n; ++j)
        {
            const double a = metric[j + n*k] / std::sqrt(eigen[k]);
            for (int r = 1; r < nr; ++r) f[r] += a * columns[j][r];
        }
        radial.push_back(std::move(f));
    }
    return radial;
}

// 4 pi/(2L+1) r_<^L/r_>^(L+1). Prefix and suffix sums share the diagonal once.
Row potential(const Row& f, int l, double dr)
{
    const int nr = dimension(f.size());
    const double scale = 4. * std::acos(-1.) * dr * dr / (2*l+1);
    Row v(nr);
    double inside = 0.;
    double outside = 0.;
    for (int j = 1; j < nr; ++j)
    {
        const double p = std::pow(double(j), l);
        inside += f[j] * j * p;
        v[j] = scale * inside / p;
    }
    for (int j = nr - 1; j > 0; --j)
    {
        const double p = std::pow(double(j), l);
        v[j] += scale * outside * p * j;
        outside += f[j] / p;
    }
    return v;
}

// Modified Gram-Schmidt in the Coulomb metric. Transform potentials in lockstep.
Columns whiten(Columns aux, int l, double dr)
{
    Columns fields;
    for (Row& f : aux)
    {
        Row v = potential(f, l, dr);
        for (size_t i = 0; i < fields.size(); ++i)
        {
            const double a = std::inner_product(f.begin(), f.end(), fields[i].begin(), 0.);
            for (size_t j = 0; j < f.size(); ++j)
            {
                f[j] -= a * aux[i][j];
                v[j] -= a * fields[i][j];
            }
        }
        const double norm = std::inner_product(f.begin(), f.end(), v.begin(), 0.);
        if (!(norm > 0.)) throw std::runtime_error("RI-RS indefinite radial Coulomb metric");
        const double scale = 1. / std::sqrt(norm);
        for (double& value : f) value *= scale;
        for (double& value : v) value *= scale;
        fields.push_back(std::move(v));
    }
    return fields;
}

int magnetic(int k)
{
    return k % 2 ? (k + 1) / 2 : -k / 2;
}
} // namespace

void validate_shells(const Basis& basis)
{
    if (basis.empty()) throw std::invalid_argument("RI-RS missing radial basis");
    const double dr = basis.front().dr;
    const int nr = dimension(basis.front().psi.size());
    constexpr int cubic_stencil = 4;
    constexpr int max_shell_l = 7; // Highest orbital channel supported by the angular expansion.
    if (!(dr > 0.) || !std::isfinite(dr) || nr < cubic_stencil) throw std::invalid_argument("RI-RS radial mesh");
    for (const Shell& s : basis)
    {
        if (s.dr != dr || s.psi.size() != size_t(nr) || s.l < 0 || s.l > max_shell_l)
            throw std::invalid_argument("RI-RS incompatible .orb shells");
        for (double v : s.psi)
            if (!std::isfinite(v)) throw std::invalid_argument("RI-RS non-finite radial value");
    }
}

Targets coulomb_targets(const Basis& basis)
{
    validate_shells(basis);
    const double dr = basis.front().dr;
    const int nr = dimension(basis.front().psi.size());
    Targets t;
    int lmax = 0;
    std::vector<int> first;
    for (const Shell& s : basis)
    {
        first.push_back(t.nao);
        t.nao += 2*s.l + 1;
        lmax = std::max(lmax, s.l);
    }
    RealGauntTable& gaunt = RealGauntTable::instance();
    gaunt.build(lmax);
    constexpr int keep[] = {3, 2, 2, 1}; // Leading s, p, d, f radial modes (26 magnetic components).
    constexpr int channels = sizeof(keep) / sizeof(keep[0]);
    const double weight = dr * std::sqrt(dr);
    const size_t pairs = size_t(t.nao)*t.nao;
    for (int l = 0; l < channels && l <= 2*lmax; ++l)
    {
        Columns products;
        std::vector<std::pair<int, int>> shells;
        for (size_t i = 0; i < basis.size(); ++i)
            for (size_t j = 0; j < basis.size(); ++j)
            {
                const Shell& a = basis[i];
                const Shell& b = basis[j];
                if (std::abs(a.l-b.l) > l || a.l+b.l < l || (a.l+b.l+l)%2) continue;
                Row f(nr);
                for (int k = 1; k < nr; ++k) f[k] = k*weight*a.psi[k]*b.psi[k];
                products.push_back(std::move(f));
                shells.emplace_back(i, j);
            }
        const Columns aux = modes(products, keep[l]);
        const Columns fields = whiten(aux, l, dr);
        for (const Row& v : fields)
        {
            const size_t offset = t.moments.size();
            t.naux += 2*l + 1;
            t.moments.resize(pairs * t.naux);
            for (size_t k = 0; k < shells.size(); ++k)
            {
                const int i = shells[k].first;
                const int j = shells[k].second;
                const int la = basis[i].l;
                const int lb = basis[j].l;
                const double radial = std::inner_product(v.begin(), v.end(), products[k].begin(), 0.);
                for (int m = 0; m <= 2*l; ++m)
                    for (int a = 0; a <= 2*la; ++a)
                        for (int b = 0; b <= 2*lb; ++b)
                        {
                            const int ma = magnetic(a);
                            const int mb = magnetic(b);
                            const int mc = magnetic(m);
                            const size_t ij = (first[i]+a)*t.nao + first[j]+b;
                            t.moments[offset + pairs*m + ij] = radial*gaunt(la, lb, l, ma, mb, mc);
                        }
            }
        }
    }
    if (!t.naux) throw std::invalid_argument("RI-RS empty radial product space");
    return t;
}
} // namespace atomic
} // namespace rirs
