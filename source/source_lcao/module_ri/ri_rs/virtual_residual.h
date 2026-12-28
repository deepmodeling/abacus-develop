#ifndef ABACUS_RIRS_VIRTUAL_RESIDUAL_H
#define ABACUS_RIRS_VIRTUAL_RESIDUAL_H

#include "virtual_pairs.h"
#include <fftw3.h>
#include <sstream>

namespace rirs
{
namespace bands
{
/// Common Fourier quadrature for a screened pair density at momentum transfer q.
struct PairMesh
{
    int side = 0;
    double cutoff = 0.;
    int length = 0;
    GammaWaves waves;
    std::vector<size_t> indices;
    Row weights;

    void prepare_weights(const Geometry& g, const Point& q, double omega, bool half)
    {
        indices.clear();
        weights.clear();
        const size_t plane = checked_product(side, side);
        const size_t points = checked_product(plane, side);
        length = dimension(points);
        for (int axis = 0; axis < 3; ++axis)
        {
            Point direction;
            direction[axis] = 1.;
            const double extent = cutoff * (direction * g.lattice).norm() + 2 * M_PI * std::abs(q[axis]);
            if (extent >= M_PI * side)
                throw std::invalid_argument("residual mesh aliases reciprocal sphere");
        }
        ReciprocalSphere sphere;
        sphere.reference = g.lattice;
        sphere.radius = cutoff;
        waves = sphere.enumerate(g.lattice, q, half);
        const double volume = std::abs(g.lattice.Det());
        for (size_t j = 0; j < waves.indices.size(); ++j)
        {
            size_t index = 0;
            for (int k : waves.indices[j])
            {
                index = index * side + (k + side) % side;
            }
            indices.push_back(index);
            const double square = waves.vectors[j].norm2();
            const double multiplicity = half && j ? 2. : 1.;
            const CoulombWave potential = short_range(square, omega);
            const double weight = std::sqrt(multiplicity * potential.value / volume);
            weights.push_back(weight * volume / length);
        }
    }

    Point fractional(int j) const
    {
        const Point index(j / side / side, j / side % side, j % side);
        return index * (1. / side);
    }
};

/// Add the low-G norm of the residual orthogonal to the Gamma RI-V projection.
struct ResidualMesh : PairMesh
{
    int bands = 0;

    void prepare(const std::string& request, const Geometry& g, const Orbitals& mo, const RangeSplit& split)
    {
        std::istringstream input(request);
        if (!(input >> side >> cutoff >> bands) || !(input >> std::ws).eof() || side <= 0
            || !(cutoff > 0.) || !std::isfinite(cutoff) || bands < 1 || bands > mo.nv)
            throw std::invalid_argument("RIRS_VIRTUAL_RESIDUAL expects FFT size, G cutoff and window");
        if (!mo.real || !(split.omega > 0.))
            throw std::invalid_argument("residual projection requires real screened Gamma orbitals");
        bands = window(mo.empty.front(), bands);
        const Point origin;
        prepare_weights(g, origin, split.omega, true);
    }

    // Reuse the metric's normalized real harmonics and Fourier phases.
    Block auxiliaries(const Geometry& g, const Kernel& kernel, const Kernel::Basis& bare) const
    {
        const double volume = std::abs(g.lattice.Det());
        if (cutoff >= kernel.radial.sphere.radius)
            throw std::invalid_argument("residual cutoff must be below the auxiliary metric cutoff");
        const GammaProjector pack(waves, kernel.radial.radial, volume, kernel.radial.split, false, true, bare);
        const int p = g.aux.back();
        Block chi(size_t(p) * indices.size());
        Row values(pack.stride());
        const UnitCell& cell = *kernel.cell;
        for (size_t j = 0; j < indices.size(); ++j)
        {
            pack(values.data(), j);
            for (int a = 0; a < cell.nat; ++a)
            {
                const int type = g.type[a];
                const Point center = cell.lat0 * cell.atoms[type].tau[cell.iat2ia[a]];
                const double dot = waves.vectors[j] * center;
                for (int i = 0; i < g.naux(a); ++i)
                {
                    const int h = pack.initial[type] + i;
                    const double angle = -dot - .5 * M_PI * pack.harmonics[h].l;
                    chi[g.aux[a] + i + size_t(p) * j] = values[h + 3] * std::polar(1., angle);
                }
            }
        }
        return chi;
    }

    Row sample(const Geometry& g, const Kernel::Basis& basis, const Orbitals& mo) const
    {
        Points grid(length);
        for (int j = 0; j < length; ++j) grid[j] = fractional(j) * g.lattice;
        const Row x = g.samples(grid, g.grid_radius, basis);
        const int nb = mo.no + bands;
        Row c(size_t(mo.m) * nb);
        for (size_t i = 0; i < c.size(); ++i) c[i] = mo.c.front()[i].real();
        GPU gpu;
        return gpu.multiply(length, nb, mo.m, x, c);
    }

    void subtract_pairs(const Row& psi, int no, Block& residual) const
    {
        Block buffer(length);
        fftw_complex* values = reinterpret_cast<fftw_complex*>(buffer.data());
        fftw_plan fft = fftw_plan_dft_3d(side, side, side, values, values, FFTW_FORWARD, FFTW_ESTIMATE);
        if (!fft) throw std::runtime_error("cannot plan RI-V pair transform");
        const int rows = bands * no;
        for (int a = 0; a < bands; ++a)
            for (int i = 0; i < no; ++i)
            {
                const double* left = psi.data() + size_t(length) * i;
                const double* right = psi.data() + size_t(length) * (no + a);
                for (int j = 0; j < length; ++j) buffer[j] = left[j] * right[j];
                fftw_execute(fft);
                for (size_t j = 0; j < indices.size(); ++j)
                    residual[i + no * a + j * rows] -= buffer[indices[j]] * weights[j];
            }
        fftw_destroy_plan(fft);
    }
};

inline Block residual_exchange(distributed::Grid& grid, const Kernel& kernel, const Kernel::Basis& basis,
                               const Kernel::Basis& bare, const Geometry& g, const Orbitals& mo,
                               const Block& v, const Block& t, const ResidualMesh& mesh)
{
    const int rows = mo.no * mesh.bands;
    const int total = mo.no * mo.nv;
    const int p = g.aux.back();
    const int ng = dimension(mesh.indices.size());
    Block low(size_t(rows) * p);
    for (int j = 0; j < p; ++j)
        std::copy_n(v.data() + size_t(j) * total, rows, low.data() + size_t(j) * rows);
    transform_pairs(grid, low, t, p, CUBLAS_OP_C);
    if (grid.rank) return {};
    distributed::ProcessGrid shape(0, 1, rows, p);
    shape.comm = MPI_COMM_SELF;
    distributed::Grid single(shape);
    Block residual;
    {
        distributed::Tile<Scalar> chi(single, p, ng);
        const Block aux = mesh.auxiliaries(g, kernel, bare);
        chi.load(aux);
        distributed::Tile<Scalar> c(single, rows, p);
        c.load(low);
        distributed::Tile<Scalar> r(single, rows, ng);
        distributed::product(r, c, chi, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
        r.save(residual);
    }
    const Row psi = mesh.sample(g, basis, mo);
    mesh.subtract_pairs(psi, mo.no, residual);
    const Block k = exchange(residual, mo.no, mesh.bands, ng, 1.);
    Block delta(size_t(mo.nv) * mo.nv);
    // The half sphere carries both members of a conjugate pair.
    for (int j = 0; j < mesh.bands; ++j)
        for (int i = 0; i < mesh.bands; ++i)
            delta[i + size_t(mo.nv) * j] = k[i + size_t(mesh.bands) * j].real();
    return delta;
}
}
}
#endif
