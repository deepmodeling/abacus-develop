#include "atomic_grid.h"
#include "source_base/constants.h"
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
using RadialCols = std::vector<RealArray>;
constexpr double zero = 0.;

// RadialCols contain r sqrt(dr) times the radial function. Diagonalizing the
// small Gram matrix gives orthonormal radial modes without forming an nr^2 kernel.
RadialCols radial_modes(const RadialCols& columns, int keep)
{
    const int n = dimension(columns.size());
    if (!n) return {};
    const int nr = dimension(columns.front().size());
    const size_t gram_elems = size_t(n)*n;
    RealArray radial_gram(gram_elems);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i <= j; ++i)
            radial_gram[i + n*j] = std::inner_product(columns[i].begin(), columns[i].end(), columns[j].begin(), zero);
    RealArray gram_eigs(n);
    constexpr int block_size = 32; // DSYEV workspace for blocked tridiagonalization.
    const int lwork = (block_size + 2) * n;
    RealArray eig_work(lwork);
    int info = 0;
    dsyev_("V", "U", &n, radial_gram.data(), &n, gram_eigs.data(), eig_work.data(), &lwork, &info);
    if (info) throw std::runtime_error("RI-RS radial eigensystem");
    RadialCols radial;
    constexpr double relative_floor = 1.e-12; // Discard numerically dependent products.
    const double min_eigen = gram_eigs.back()*relative_floor;
    for (int k = n - 1; k >= 0 && k >= n - keep; --k)
    {
        if (!(gram_eigs[k] > min_eigen)) break;
        RealArray mode(nr);
        for (int j = 0; j < n; ++j)
        {
            const double mode_coeff = radial_gram[j + n*k] / std::sqrt(gram_eigs[k]);
            for (int r = 1; r < nr; ++r) mode[r] += mode_coeff * columns[j][r];
        }
        radial.push_back(std::move(mode));
    }
    return radial;
}

// 4 pi/(2L+1) r_<^L/r_>^(L+1). Prefix and suffix sums share the diagonal once.
RealArray coulomb_rad(const RealArray& radial_prod, int l, double dr)
{
    const int nr = dimension(radial_prod.size());
    const double scale = ModuleBase::FOUR_PI * dr * dr / (2*l+1);
    RealArray radial_pot(nr);
    double inside = 0.;
    double outside = 0.;
    for (int j = 1; j < nr; ++j)
    {
        const double r_power = std::pow(double(j), l);
        inside += radial_prod[j] * j * r_power;
        radial_pot[j] = scale * inside / r_power;
    }
    for (int j = nr - 1; j > 0; --j)
    {
        const double r_power = std::pow(double(j), l);
        radial_pot[j] += scale * outside * r_power * j;
        outside += radial_prod[j] / r_power;
    }
    return radial_pot;
}

// Modified Gram-Schmidt in the Coulomb metric. Transform potentials in lockstep.
RadialCols coulomb_ortho(RadialCols aux, int l, double dr)
{
    RadialCols fields;
    for (RealArray& radial_prod : aux)
    {
        RealArray radial_pot = coulomb_rad(radial_prod, l, dr);
        for (size_t i = 0; i < fields.size(); ++i)
        {
            const double overlap = std::inner_product(radial_prod.begin(), radial_prod.end(), fields[i].begin(), zero);
            for (size_t j = 0; j < radial_prod.size(); ++j)
            {
                radial_prod[j] -= overlap * aux[i][j];
                radial_pot[j] -= overlap * fields[i][j];
            }
        }
        const double norm = std::inner_product(radial_prod.begin(), radial_prod.end(), radial_pot.begin(), zero);
        if (!(norm > 0.)) throw std::runtime_error("RI-RS indefinite radial Coulomb metric");
        const double scale = 1. / std::sqrt(norm);
        for (double& value : radial_prod) value *= scale;
        for (double& value : radial_pot) value *= scale;
        fields.push_back(std::move(radial_pot));
    }
    return fields;
}

int lm_to_m(int k)
{
    return k % 2 ? (k + 1) / 2 : -k / 2;
}
} // namespace

void validate_shells(const NaoShells& basis)
{
    if (basis.empty()) throw std::invalid_argument("RI-RS missing radial basis");
    const double dr = basis.front().dr;
    const int nr = dimension(basis.front().psi.size());
    constexpr int cubic_stencil = 4;
    constexpr int max_shell_l = 7; // Highest orbital channel supported by the angular expansion.
    const bool valid_dr = dr > 0. && std::isfinite(dr);
    if (!valid_dr || nr < cubic_stencil) throw std::invalid_argument("RI-RS radial mesh");
    for (const NaoShell& s : basis)
    {
        const bool same_mesh = s.dr == dr && s.psi.size() == size_t(nr);
        const bool valid_l = s.l >= 0 && s.l <= max_shell_l;
        if (!same_mesh || !valid_l)
            throw std::invalid_argument("RI-RS incompatible .orb shells");
        for (double v : s.psi)
            if (!std::isfinite(v)) throw std::invalid_argument("RI-RS non-finite radial value");
    }
}

PairMoments coulomb_targets(const NaoShells& basis)
{
    validate_shells(basis);
    const double dr = basis.front().dr;
    const int nr = dimension(basis.front().psi.size());
    PairMoments targets;
    int lmax = 0;
    std::vector<int> first;
    for (const NaoShell& s : basis)
    {
        first.push_back(targets.nao);
        targets.nao += 2*s.l + 1;
        lmax = std::max(lmax, s.l);
    }
    RealGauntTable& gaunt = RealGauntTable::instance();
    gaunt.build(lmax);
    constexpr int keep[] = {3, 2, 2, 1}; // Leading s, p, d, f radial modes (26 magnetic components).
    constexpr int channels = sizeof(keep) / sizeof(keep[0]);
    const double weight = dr * std::sqrt(dr);
    const size_t pairs = size_t(targets.nao)*targets.nao;
    for (int l = 0; l < channels && l <= 2*lmax; ++l)
    {
        RadialCols products;
        std::vector<std::pair<int, int>> shells;
        for (size_t i = 0; i < basis.size(); ++i)
            for (size_t j = 0; j < basis.size(); ++j)
            {
                const NaoShell& bra_shell = basis[i];
                const NaoShell& ket_shell = basis[j];
                const int diff_l = bra_shell.l-ket_shell.l;
                const int sum_l = bra_shell.l+ket_shell.l;
                if (std::abs(diff_l) > l || sum_l < l) continue;
                if ((sum_l+l)%2) continue;
                RealArray f(nr);
                for (int k = 1; k < nr; ++k) f[k] = k*weight*bra_shell.psi[k]*ket_shell.psi[k];
                products.push_back(std::move(f));
                shells.emplace_back(i, j);
            }
        const RadialCols aux = radial_modes(products, keep[l]);
        const RadialCols fields = coulomb_ortho(aux, l, dr);
        for (const RealArray& v : fields)
        {
            const size_t offset = targets.moments.size();
            targets.naux += 2*l + 1;
            const size_t moment_count = pairs*targets.naux;
            targets.moments.resize(moment_count);
            for (size_t k = 0; k < shells.size(); ++k)
            {
                const int i = shells[k].first;
                const int j = shells[k].second;
                const int la = basis[i].l;
                const int lb = basis[j].l;
                const double radial = std::inner_product(v.begin(), v.end(), products[k].begin(), zero);
                for (int m = 0; m <= 2*l; ++m)
                    for (int a = 0; a <= 2*la; ++a)
                        for (int b = 0; b <= 2*lb; ++b)
                        {
                            const int ma = lm_to_m(a);
                            const int mb = lm_to_m(b);
                            const int mc = lm_to_m(m);
                            const size_t ij = (first[i]+a)*targets.nao + first[j]+b;
                            targets.moments[offset + pairs*m + ij] = radial*gaunt(la, lb, l, ma, mb, mc);
                        }
            }
        }
    }
    if (!targets.naux) throw std::invalid_argument("RI-RS empty radial product space");
    return targets;
}
} // namespace atomic
} // namespace rirs
