#ifndef ABACUS_RIRS_VIRTUAL_PAIRS_H
#define ABACUS_RIRS_VIRTUAL_PAIRS_H

#include "bloch_exchange.h"
#include "virtual_spectrum.h"

namespace rirs
{
namespace bands
{
struct Orbital
{
    int k;
    int band;
};

struct Pair
{
    Orbital i;
    Orbital a;
};

struct Orbitals
{
    int no = 0;
    int nv = 0;
    int m = 0;
    std::vector<Block> c;
    std::vector<Block> sampled;
    std::vector<int> indices;
    std::vector<Levels> empty;
    std::vector<Levels> occupied_levels;
    std::vector<Levels> occupations;
    std::vector<Block> old_k;
    bool real = true;

    // Match by momentum, independently of the order in KPT.
    std::vector<Pair> pairs(const Mesh& mesh, int q, bool occupied_pairs) const
    {
        std::vector<Pair> list;
        for (size_t ka = 0; ka < c.size(); ++ka)
        {
            const int origin = indices[ka];
            const int source = mesh.difference(mesh.cells[origin], mesh.cells[q]);
            const int ki = std::find(indices.begin(), indices.end(), source) - indices.begin();
            const int first = occupied_pairs ? 0 : no;
            const int end = occupied_pairs ? no : no + nv;
            for (int a = first; a < end; ++a)
                for (int i = 0; i < no; ++i)
                {
                    if (occupied_pairs && real && i > a) continue;
                    list.push_back({{ki, i}, {int(ka), a}});
                }
        }
        return list;
    }

    Scalar coefficient(Orbital o, int mu) const
    {
        return c[o.k][mu + size_t(m) * o.band];
    }

    void sample(const Block& x, int n, int k)
    {
        Block& psi = sampled[k];
        psi.resize(size_t(n) * (no + nv));
        for (int b = 0; b < no + nv; ++b)
            for (int j = 0; j < m; ++j)
            {
                const Scalar w = c[k][j + size_t(m) * b];
                for (int s = 0; s < n; ++s) psi[s + size_t(n) * b] += x[s + size_t(n) * j] * w;
            }
    }
};

// The image grid groups AO columns by translation. Keep all sample
// rows independent while folding each image with its Bloch phase.
inline Block fold_samples(const Row& values, const Mesh& mesh, const std::vector<CellIndex>& shifts,
                          int k, size_t columns)
{
    if (values.size() != columns * shifts.size()) throw std::invalid_argument("Bloch sample shape");
    Block x(columns);
    for (size_t j = 0; j < shifts.size(); ++j)
    {
        const Scalar phase = Mesh::phase(mesh.transfers[k], shifts[j]);
        for (size_t u = 0; u < columns; ++u) x[u] += phase * values[u + columns * j];
    }
    return x;
}

inline void bloch_samples(Orbitals& mo, const BlochExchange& ex, const Kernel::Basis& basis)
{
    const int n = ex.points.size();
    const size_t columns = size_t(n) * mo.m;
    const Row values = ex.fine.orbitals.samples(ex.points, ex.cutoff, basis);
    for (size_t k = 0; k < mo.c.size(); ++k)
    {
        const Block x = fold_samples(values, ex.mesh, ex.fine.shifts, mo.indices[k], columns);
        mo.sample(x, n, k);
    }
}

// Recover psi_i * conj(psi_a) from the existing squared-density kernels.
// At a non-self-inverse transfer only this cross term survives the DFT.
inline Block integrals(const Orbitals& mo, const std::vector<Pair>& pairs, const Mesh& mesh, int q,
                       int p, const std::function<Block(const Row&, int)>& project)
{
    const bool separate = mesh.opposite(q) == q;
    const int components = mo.real ? 2 : separate ? 4 : 1;
    const bool complex_gamma = !mo.real && mesh.count == 1;
    const int rows = complex_gamma ? components * 2 : components;
    const int parts = mesh.count == 1 ? 1 : 2;
    const Scalar factors[] = {1., -1., Scalar(0., 1.), Scalar(0., -1.)};
    const double scale = separate ? .25 / mesh.count : 1. / mesh.count;
    Block g(pairs.size() * p);
    const size_t limit = std::max(1, 4096 / rows);
    for (size_t start = 0; start < pairs.size(); start += limit)
    {
        const int width = std::min(limit, pairs.size() - start);
        const int count = width * rows;
        Row coefficients(size_t(count) * mo.m * mesh.count * parts);
        for (int r = 0; r < mesh.count; ++r)
            for (int l = 0; l < width; ++l)
            {
                const Pair& pair = pairs[start + l];
                const Scalar left = mesh.phases[r + size_t(mesh.count) * mo.indices[pair.i.k]];
                const Scalar right = mesh.phases[r + size_t(mesh.count) * mo.indices[pair.a.k]];
                for (int mu = 0; mu < mo.m; ++mu)
                {
                    const Scalar u = left * mo.coefficient(pair.i, mu);
                    const Scalar v = right * mo.coefficient(pair.a, mu);
                    const size_t base = size_t(count) * (mu + size_t(mo.m) * r) + l * rows;
                    for (int b = 0; b < components; ++b)
                    {
                        const Scalar z = u + factors[b] * v;
                        coefficients[parts * (base + b)] = z.real();
                        if (complex_gamma) coefficients[base + b + components] = z.imag();
                        if (parts == 2) coefficients[2 * (base + b) + 1] = z.imag();
                    }
                }
            }
        const Block squares = project(coefficients, count);
        for (int j = 0; j < p; ++j)
            for (int l = 0; l < width; ++l)
            {
                Scalar z = 0.;
                const size_t base = size_t(count) * j + l * rows;
                for (int b = 0; b < rows; ++b) z += factors[b % components] * squares[base + b];
                g[start + l + pairs.size() * j] = scale * z;
            }
    }
    return g;
}

inline void whiten_pairs(distributed::Grid& grid, Block& g, const Block& t, int p)
{
    const int rows = dimension(g.size() / p);
    distributed::Tile<Scalar> b(grid, rows, p);
    distributed::Tile<Scalar> v(grid, p, p);
    distributed::Tile<Scalar> w(grid, rows, p);
    b.load(g);
    distributed::load_whitening(v, t);
    distributed::product(w, b, v, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    w.save(g);
}

template<class CV>
Block transfer_metric(distributed::Grid& grid, CV& cv, const UnitCell& cell, const Point& shift, RadialTable& radial, int p)
{
    Block v;
    const Block* empty = nullptr;
    shifted_metric(cv, cell, grid, shift, radial, empty, false, v);
    distributed::Tile<Scalar> metric(grid, p, p);
    metric.load(v);
    Block t;
    distributed::whiten(metric, t);
    return t;
}

}
}
#endif
