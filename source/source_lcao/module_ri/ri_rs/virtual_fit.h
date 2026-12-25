#ifndef ABACUS_RIRS_VIRTUAL_FIT_H
#define ABACUS_RIRS_VIRTUAL_FIT_H

#include "virtual_pairs.h"
#include <chrono>

namespace rirs
{
namespace bands
{
// Report post-processing time independently of the converged SCF timer.
inline double projection_seconds()
{
    const std::chrono::steady_clock::duration elapsed = std::chrono::steady_clock::now().time_since_epoch();
    return std::chrono::duration<double>(elapsed).count();
}

struct Augmentation
{
    double eta;
    int bands;
    double seconds;
    std::vector<Block> correction;
};

// Each row contains one pair sampled on the same interpolation points as X.
// Use triangular pairs only for real Gamma and restore their multiplicities.
inline Block products(const Orbitals& mo, const std::vector<Pair>& pairs, int n)
{
    Block u(size_t(n) * pairs.size());
    for (size_t j = 0; j < pairs.size(); ++j)
    {
        const Pair& pair = pairs[j];
        const Scalar* i = mo.sampled[pair.i.k].data() + size_t(pair.i.band) * n;
        const Scalar* a = mo.sampled[pair.a.k].data() + size_t(pair.a.band) * n;
        for (int s = 0; s < n; ++s) u[j + pairs.size() * s] = i[s] * std::conj(a[s]);
    }
    return u;
}

struct Fit
{
    distributed::Tile<Scalar> gram;
    distributed::Tile<Scalar> rhs;

    Fit(distributed::Grid& grid, int n, int p) : gram(grid, n, n), rhs(grid, n, p) {}

    void add(Block u, Block g, const Row& weights, double accumulate)
    {
        const int n = gram.m;
        const int p = rhs.n;
        const int rows = dimension(weights.size());
        for (int j = 0; j < n; ++j)
            for (int l = 0; l < rows; ++l) u[l + size_t(j) * rows] *= weights[l];
        for (int j = 0; j < p; ++j)
            for (int l = 0; l < rows; ++l) g[l + size_t(j) * rows] *= weights[l];

        distributed::Tile<Scalar> samples(gram.grid, rows, n);
        distributed::Tile<Scalar> integrals(gram.grid, rows, p);
        samples.load(u);
        integrals.load(g);
        distributed::product(gram, samples, samples, CUBLAS_OP_C, CUBLAS_OP_N, 1., accumulate);
        distributed::product(rhs, samples, integrals, CUBLAS_OP_C, CUBLAS_OP_N, 1., accumulate);
    }

    // Robust exchange is g^H g - (g-U Z)^H (g-U Z), in pair space.
    Block residual(const Block& u, const Block& g)
    {
        const int n = gram.m;
        const int p = rhs.n;
        const int rows = dimension(g.size() / p);
        Row scale(n);
        gram.transform([&](Scalar* panel, int first, int width) {
            for (int j = 0; j < width; ++j)
            {
                const int s = first + j;
                const double d = std::max(1.e-30, panel[s + size_t(n) * j].real());
                scale[s] = 1. / std::sqrt(d);
            }
        });
        distributed::prepare_gram(gram, scale);
        distributed::factor(gram, "augmented RI-RS Gram");
        distributed::solve(gram, rhs, scale);
        gram.release();
        distributed::Tile<Scalar> samples(rhs.grid, rows, n);
        distributed::Tile<Scalar> diff(rhs.grid, rows, p);
        samples.load(u);
        diff.load(g);
        distributed::product(diff, samples, rhs, CUBLAS_OP_N, CUBLAS_OP_N, -1., 1.);
        Block values;
        diff.save(values);
        return values;
    }
};

inline void accumulate(const Orbitals& mo, const Block& rows, int p, double sign, std::vector<Block>& operators)
{
    const int nk = mo.c.size();
    const size_t pairs = size_t(mo.no) * mo.nv;
    const double weight = sign / nk;
    for (int k = 0; k < nk; ++k)
    {
        Block g(pairs * p);
        for (int j = 0; j < p; ++j)
        {
            const size_t offset = pairs * (k + size_t(j) * nk);
            std::copy_n(rows.data() + offset, pairs, g.data() + pairs * j);
        }
        const Block op = exchange(g, mo.no, mo.nv, p, weight);
        Block& sum = operators[k];
        if (sum.empty()) sum.resize(op.size());
        for (size_t j = 0; j < op.size(); ++j) sum[j] += op[j];
    }
}

inline void augment(distributed::Grid& grid, const Orbitals& mo, int n, int p,
                    const std::vector<Pair>& oo, const Block& occupied_g, const std::vector<Pair>& ov,
                    const Block& virtual_g, std::vector<Augmentation>& fits)
{
    const Block occupied_u = products(mo, oo, n);
    const Block virtual_u = products(mo, ov, n);
    Row multiplicity(oo.size(), 1.);
    if (mo.real)
        for (size_t i = 0; i < oo.size(); ++i)
            if (oo[i].i.band != oo[i].a.band) multiplicity[i] = std::sqrt(2.);
    for (Augmentation& fit : fits)
    {
        const double start = projection_seconds();
        Row weights(ov.size());
        for (size_t i = 0; i < ov.size(); ++i)
        {
            const Pair& pair = ov[i];
            const int count = window(mo.empty[pair.a.k], fit.bands);
            if (pair.a.band < mo.no + count) weights[i] = std::sqrt(fit.eta);
        }
        Fit normal(grid, n, p);
        normal.add(occupied_u, occupied_g, multiplicity, 0.);
        normal.add(virtual_u, virtual_g, weights, 1.);
        const Block residual = normal.residual(virtual_u, virtual_g);
        accumulate(mo, residual, p, -1., fit.correction);
        fit.seconds += projection_seconds() - start;
    }
}
}
}
#endif
