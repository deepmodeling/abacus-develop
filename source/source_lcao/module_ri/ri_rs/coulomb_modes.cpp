#include "coulomb_projection.h"
#include "bloch.h"
#include "kernels.h"
#include "distributed_matrix.h"
#include "distribution.h"
#include "gpu.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace rirs
{
namespace distributed
{
// Bloch owners may belong to a q subgroup. Local Gamma owners use the
// same world reduction as the rest of the local fitting algorithm.
void FourierDomain::sum(Row& panel, size_t count) const
{
    if (grid) sum_matrix(panel.data(), count, grid->comm);
    else sum_blocks(panel.data(), count);
}

namespace
{
constexpr int shift_tile = 4;

int residue(int value, int period)
{
    const int r = value % period;
    return r < 0 ? r + period : r;
}

int periodic_index(int i, int j, int k, const TranslationGrid& grid)
{
    return residue(i, grid.nx) + grid.nx * (residue(j, grid.ny) + grid.ny * residue(k, grid.nz));
}

int pair_shift(int a, int b, const TranslationGrid& grid)
{
    const int plane = grid.nx * grid.ny;
    const int x = a % grid.nx - b % grid.nx;
    const int y = a / grid.nx % grid.ny - b / grid.nx % grid.ny;
    const int z = a / plane - b / plane;
    return periodic_index(x, y, z, grid);
}

// Exact translates share orbital amplitudes. Defects keep their own centers
// and use the identity translation, even when they belong to the same species.
struct FourierModes
{
    std::vector<int> offset;
    std::vector<int> cell;
    std::vector<int> modes;
    std::vector<std::vector<size_t>> waves;
    Row orbitals;
    std::vector<Complex> twist;
    int channels = 0;

    FourierModes(const Geometry& g, const Points& centers, const TranslationGrid& grid,
                 const GammaProjector& pack, const FourierDomain& domain, const Point& transfer)
    {
        const size_t atoms = centers.size();
        offset.resize(atoms);
        cell = grid.cell;
        const size_t families = grid.sublattices.size();
        std::vector<int> base(families, -1);
        for (int a = 0; a < int(cell.size()); ++a)
        {
            const int family = grid.family[a];
            Point origin = centers[a];
            if (family < 0) cell[a] = 0;
            else
            {
                if (base[family] >= 0)
                {
                    offset[a] = base[family];
                    continue;
                }
                base[family] = channels;
                const Row& r = grid.sublattices[family].origin;
                origin = Point(r[0], r[1], r[2]);
            }
            offset[a] = channels;
            for (int l = 0; l < g.naux(a); ++l)
                pack.describe(orbitals, origin, a, g.type[a], l, 0);
            channels += g.naux(a);
        }

        // Every rank can check for empty residues before the first collective.
        for (size_t q = domain.rank; q < size_t(grid.cells); q += domain.ranks) modes.push_back(q);
        const size_t local_modes = modes.size();
        waves.resize(local_modes);
        std::vector<char> occupied(grid.cells);
        for (size_t i = 0; i < pack.waves.indices.size(); ++i)
        {
            const ReciprocalSphere::Index& d = pack.waves.indices[i];
            const int q = periodic_index(d[0], d[1], d[2], grid);
            occupied[q] = 1;
            if (q % domain.ranks == domain.rank) waves[q / domain.ranks].push_back(i);
        }
        if (std::find(occupied.begin(), occupied.end(), 0) != occupied.end())
            throw std::invalid_argument("unoccupied Fourier mode");
        if (!transfer.norm2()) return;
        twist.resize(grid.cells);
        for (int r = 0; r < grid.cells; ++r)
        {
            const double turns = transfer.x * (r % grid.nx) / grid.nx
                               + transfer.y * (r / grid.nx % grid.ny) / grid.ny
                               + transfer.z * (r / (grid.nx * grid.ny)) / grid.nz;
            const double angle = 2 * M_PI * turns;
            twist[r] = std::polar(1., angle);
        }
    }

    // Keep only the current shift panel on host and device.
    void phases(const TranslationGrid& grid, int first, int count, Row& phase, Row& quadrature) const
    {
        phase.clear();
        quadrature.clear();
        for (int r = first; r < first + count; ++r)
            for (int q : modes)
            {
                const double dot = double(q % grid.nx) * (r % grid.nx) / grid.nx
                                 + double(q / grid.nx % grid.ny) * (r / grid.nx % grid.ny) / grid.ny
                                 + double(q / (grid.nx * grid.ny)) * (r / (grid.nx * grid.ny)) / grid.nz;
                const double angle = 2 * M_PI * dot;
                const double cosine = std::cos(angle);
                const double sine = std::sin(angle);
                phase.push_back(cosine);
                phase.push_back(sine);
                if (!twist.empty())
                {
                    quadrature.push_back(sine);
                    quadrature.push_back(-cosine);
                }
            }
    }
};

// Transform the orbital-pair axis without narrowing the leading dimensions.
void project_pairs(cublasHandle_t handle, cublasOperation_t op, size_t pairs, int cols, int inner,
                   const double* source, const double* phase, int stride, double beta, double* target)
{
    const double one = 1.;
    if (pairs <= INT_MAX)
    {
        const int rows = static_cast<int>(pairs);
        const cublasStatus_t status = cublasDgemm(handle, CUBLAS_OP_N, op, rows, cols, inner, &one, source, rows,
                                                   phase, stride, &beta, target, rows);
        check(status, "Fourier translation");
        return;
    }
#if CUDART_VERSION >= 12000
    const cublasStatus_t status = cublasDgemm_64(handle, CUBLAS_OP_N, op, pairs, cols, inner, &one, source, pairs,
                                                  phase, stride, &beta, target, pairs);
    check(status, "wide Fourier translation");
#else
    // CUDA 11 has 64-bit pointer offsets but only LP64 GEMM dimensions.
    matrix_chunks(pairs, 1, [&](size_t start, int rows) {
        for (int k = 0; k < inner; ++k)
        {
            const double scale = k ? 1. : beta;
            const double* left = source + size_t(k)*pairs + start;
            for (int j = 0; j < cols; ++j)
            {
                const size_t index = op == CUBLAS_OP_N ? k + size_t(j)*stride : j + size_t(k)*stride;
                double* out = target + size_t(j)*pairs + start;
                const double* factor = phase + index;
                const cublasStatus_t status = cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, 1, 1,
                                                           &one, left, rows, factor, 1, &scale, out, rows);
                check(status, "Fourier translation column");
            }
        }
    });
#endif
}

inline void mode_value(double& element, const Complex& value) { element = value.real(); }
inline void mode_value(Complex& element, const Complex& value) { element = value; }

// Group only the spans owned by this process. The local fit contributes
// its neighbor blocks without allocating a dense atom-pair table.
template<class T>
struct ModePair
{
    const OrbitalRange* left;
    const OrbitalRange* right;
    const MetricColumns<T>* block;
};

template<class T>
using ShiftGroups = std::vector<std::vector<ModePair<T>>>;

template<class T>
ShiftGroups<T> group_shifts(const TranslationGrid& grid, const FourierModes& modes,
                            const std::vector<MetricRow<T>>& tiles)
{
    ShiftGroups<T> groups(grid.cells);
    for (const MetricRow<T>& tile : tiles)
        for (const MetricColumns<T>& block : tile.blocks)
            for (const OrbitalRange& u : tile.left)
                for (const OrbitalRange& v : block.right)
                {
                    const int shift = pair_shift(modes.cell[u.atom], modes.cell[v.atom], grid);
                    groups[shift].push_back({&u, &v, &block});
                }
    return groups;
}

struct ForceTerm
{
    int atom;
    double value;
};

// Gather an adjoint into the compressed basis, or scatter its forward
// projection. A sparse shift stores only the force terms it touches.
template<class T>
void contract_shift(const FourierModes& modes, const std::vector<ModePair<T>>& pairs,
                    bool transpose, double* real, double* imag, std::vector<ForceTerm>* forces)
{
    for (const ModePair<T>& pair : pairs)
    {
        const OrbitalRange& u = *pair.left;
        const OrbitalRange& v = *pair.right;
        const MetricColumns<T>& block = *pair.block;
        const int row = modes.offset[u.atom] + u.offset;
        const int col = modes.offset[v.atom] + v.offset;
        Complex factor = 1.;
        if (imag)
            factor = modes.twist[modes.cell[u.atom]] * std::conj(modes.twist[modes.cell[v.atom]]);
        const Complex conjugate = std::conj(factor);
        double sum = 0.;
        for (int j = 0; j < v.count; ++j)
        {
            const size_t local = u.begin + size_t(v.begin + j) * block.rows;
            const size_t mode = row + size_t(col + j) * modes.channels;
            for (int i = 0; i < u.count; ++i)
            {
                if (transpose)
                {
                    const Complex entry = (*block.adjoint)[local + i] * conjugate;
                    real[mode + i] += entry.real();
                    if (imag) imag[mode + i] += entry.imag();
                    continue;
                }
                const double sine = imag ? imag[mode + i] : 0.;
                const Complex value = factor * Complex(real[mode + i], sine);
                if (block.adjoint) sum += std::real(std::conj((*block.adjoint)[local + i]) * value);
                else mode_value((*block.metric)[local + i], value);
            }
        }
        if (forces)
        {
            if (forces->empty() || forces->back().atom != u.atom)
                forces->push_back({u.atom, 0.});
            forces->back().value += 2 * sum;
        }
    }
}

// Transpose the shift sum for stress. For values and forces, apply the
// forward transform before reducing each local mode contribution.
void transform_panel(cublasHandle_t handle, const FourierDomain& domain, size_t pairs, int width, int count,
                     double* coefficients, Buffer& panel, const double* phase, Row& host,
                     bool transpose, double beta)
{
    const size_t entries = size_t(count) * pairs;
    if (transpose)
    {
        domain.sum(host, entries);
        upload(panel.data, host.data(), entries);
        project_pairs(handle, CUBLAS_OP_T, pairs, width, count, panel.data, phase, width, beta, coefficients);
    }
    else
    {
        project_pairs(handle, CUBLAS_OP_N, pairs, count, width, coefficients, phase, width, 0., panel.data);
        download(host.data(), panel.data, entries);
        domain.sum(host, entries);
    }
}

template<class T>
void assemble_modes(const TranslationGrid& grid, const FourierModes& modes, const ShiftGroups<T>& groups,
                    cublasHandle_t handle, const FourierDomain& domain, Buffer& coefficients, Buffer& panel,
                    bool transpose, Row& forces)
{
    const size_t pairs = size_t(modes.channels) * modes.channels;
    const size_t components = 2 * modes.modes.size();
    const int width = dimension(components);
    const bool shifted = !modes.twist.empty();
    const size_t capacity = size_t(shift_tile) * pairs;
    panel.reserve(capacity);
    Row real(capacity);
    Row imag;
    if (shifted) imag.resize(capacity);
    const bool derivative = !transpose && !forces.empty();
    std::vector<ForceTerm> partial[shift_tile];
    Row phase;
    Row quadrature;
    Buffer cosine;
    Buffer sine;
    for (size_t offset = 0; offset < size_t(grid.cells); offset += shift_tile)
    {
        const int first = static_cast<int>(offset);
        const int remaining = grid.cells - first;
        const int count = std::min(shift_tile, remaining);
        modes.phases(grid, first, count, phase, quadrature);
        cosine.load(phase);
        if (shifted) sine.load(quadrature);
        if (transpose)
        {
            const size_t entries = size_t(count) * pairs;
            std::fill_n(real.data(), entries, 0.);
            if (shifted) std::fill_n(imag.data(), entries, 0.);
        }
        const int axes = derivative ? 3 : 1;
        for (int axis = 0; axis < axes; ++axis)
        {
            double* source = coefficients.data + size_t(axis) * width * pairs;
            if (!transpose)
            {
                transform_panel(handle, domain, pairs, width, count, source, panel, cosine.data, real, false, 0.);
                if (shifted)
                    transform_panel(handle, domain, pairs, width, count, source, panel, sine.data, imag, false, 0.);
            }
            #pragma omp parallel for schedule(dynamic)
            for (int s = 0; s < count; ++s)
            {
                double* re = real.data() + size_t(s) * pairs;
                double* im = shifted ? imag.data() + size_t(s) * pairs : nullptr;
                const std::vector<ModePair<T>>& group = groups[first + s];
                partial[s].clear();
                std::vector<ForceTerm>* force = derivative ? &partial[s] : nullptr;
                contract_shift(modes, group, transpose, re, im, force);
            }
            if (transpose)
            {
                const double beta = first ? 1. : 0.;
                transform_panel(handle, domain, pairs, width, count, source, panel, cosine.data, real, true, beta);
                if (shifted)
                    transform_panel(handle, domain, pairs, width, count, source, panel, sine.data, imag, true, 1.);
            }
            if (derivative)
                for (int s = 0; s < count; ++s)
                    for (const ForceTerm& term : partial[s])
                        forces[size_t(3) * term.atom + axis] += term.value;
        }
    }
}
} // namespace

template<class T>
Row project_modes(const Geometry& g, const Points& centers, const GammaProjector& pack,
                  const TranslationGrid& grid, const FourierDomain& domain, const Point& transfer,
                  const std::vector<MetricRow<T>>& tiles, bool differentiate)
{
    const FourierModes modes(g, centers, grid, pack, domain, transfer);
    const ShiftGroups<T> groups = group_shifts(grid, modes, tiles);
    const int channels = modes.channels;
    const size_t pairs = size_t(channels) * channels;
    const size_t components = 2 * modes.modes.size();
    const size_t pitch = checked_product(components, pairs);
    const int axes = differentiate ? 3 : 1;
    const size_t entries = checked_product(axes, pitch);
    constexpr int chunk = 2048;
    const size_t capacity = size_t(2) * channels * chunk;
    BlasHandle workspace;
    cublasHandle_t handle = workspace.handle;
    Buffer chi;
    Buffer quadrature;
    Buffer derivative;
    Buffer coefficients;
    Buffer orbitals;
    Buffer panel;
    Buffer stress;
    WavePackets packets;
    chi.reserve(capacity);
    quadrature.reserve(capacity);
    if (differentiate) derivative.reserve(capacity);
    orbitals.load(modes.orbitals);
    coefficients.reserve(entries);
    const bool strain = differentiate && pack.strain;
    const size_t nf = differentiate ? 3 * centers.size() : 0;
    Row response(nf);
    if (strain)
    {
        const Row zero(9);
        stress.load(zero);
        assemble_modes(grid, modes, groups, handle, domain, coefficients, panel, true, response);
    }

    const int stride = pack.stride();
    for (size_t q = 0; q < modes.modes.size(); ++q)
    {
        const std::vector<size_t>& indices = modes.waves[q];
        double* mode = coefficients.data + 2 * q * pairs;
        if (strain)
        {
            // Preserve both strain components before force axis 0 reuses them.
            const size_t bytes = 2 * pairs * sizeof(double);
            const cudaError_t status = cudaMemcpy(panel.data, mode, bytes, cudaMemcpyDeviceToDevice);
            check(status, "strain mode");
        }
        for (size_t first = 0; first < indices.size(); first += chunk)
        {
            const int count = packets.load(pack, &indices, first, chunk);
            const bool initial = first == 0;
            fourier_mode(handle, channels, count, stride, packets.device.data, orbitals.data,
                         chi.data, quadrature.data, derivative.data, mode, pitch, initial);
            if (strain)
                gamma_mode_strain(handle, channels, count, stride, packets.device.data, orbitals.data,
                                  chi.data, quadrature.data, derivative.data, panel.data, stress.data);
        }
    }
    assemble_modes(grid, modes, groups, handle, domain, coefficients, panel, false, response);
    if (strain)
    {
        const size_t total = nf + 9;
        response.resize(total);
        double* tensor = response.data() + nf;
        download(tensor, stress.data, 9);
    }
    return response;
}

template Row project_modes<double>(const Geometry&, const Points&, const GammaProjector&, const TranslationGrid&,
                                   const FourierDomain&, const Point&, const std::vector<MetricRow<double>>&, bool);
template Row project_modes<Complex>(const Geometry&, const Points&, const GammaProjector&, const TranslationGrid&,
                                    const FourierDomain&, const Point&, const std::vector<MetricRow<Complex>>&, bool);
} // namespace distributed
} // namespace rirs
