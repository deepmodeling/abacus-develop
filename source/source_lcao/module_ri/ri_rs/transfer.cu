#include "transfer.h"
#include "distribution.h"
#include "quadrature_gpu.h"
#include "potential_gpu.h"
#include "orbital_grid.h"
#include <algorithm>
#include <climits>
#include <memory>
#include <stdexcept>

namespace rirs
{
namespace
{
// Per shift: cos(q.J), sin(q.J), twist, followed by the J-l lookup.
// Per translation l the final table stores cos(q.l), sin(q.l).
template<bool scatter>
__global__ void gather_translation(TransferBatch grid, int n, int active, int l, int part,
                                    const double* mapping, double* packed)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int j = sample_column();
    if (i >= n || j >= active) return;
    const int col = mapping ? int(mapping[j]) : j;
    const int shift = col / grid.ao;
    const double* table = grid.translations + size_t(shift) * (size_t(grid.cells) + 4);
    const int r = int(table[size_t(4) + l]);
    const size_t source = i + size_t(n) * (col % grid.ao + size_t(r) * grid.ao);
    const size_t index = i + size_t(n) * j;
    if (grid.components == 1)
    {
        if (scatter) grid.response[source] += packed[index];
        else packed[index] = grid.density[source];
        return;
    }
    const double re = part ? -table[3] : table[2];
    const double im = part ? table[2] : table[3];
    if (!scatter)
        packed[index] = grid.density[2 * source] * re + grid.density[2 * source + 1] * im;
    else
    {
        // Shifted meshes can have multiple twists in the same BvK class.
        atomicAdd(grid.response + 2 * source, re * packed[index]);
        atomicAdd(grid.response + 2 * source + 1, im * packed[index]);
    }
}

template<bool scatter>
__global__ void fold_transfer(TransferBatch grid, size_t width, double* images, double* projected, bool add)
{
    const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= width) return;
    double re = 0.;
    double im = 0.;
    if (scatter)
    {
        re = projected[i];
        if (grid.parts == 2) im = projected[i + width];
    }
    for (int j = 0; j < grid.shifts; ++j)
    {
        const double* phase = grid.translations + size_t(j) * (size_t(grid.cells) + 4);
        double& value = images[i + size_t(j) * width];
        if (scatter)
        {
            const double component = re * phase[0] + im * phase[1];
            value = add ? value + component : component;
        }
        else
        {
            re += value * phase[0];
            im += value * phase[1];
        }
    }
    if (!scatter)
    {
        projected[i] = re;
        if (grid.parts == 2) projected[i + width] = im;
    }
}

__global__ void pair_transfer(TransferBatch grid, int n, int s, int l, const double* points,
                              const double* o, double* pair, const double* projection, double* back, bool add)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= n) return;
    const size_t i = row + size_t(n) * blockIdx.y;
    const size_t width = size_t(n) * s;
    const double* phase = grid.translations + size_t(grid.shifts) * (size_t(grid.cells) + 4) + size_t(2) * l;
    if (pair)
    {
        const double square = o[i] * o[i] * points[4 * blockIdx.y + 3];
        pair[i] += phase[0] * square;
        if (grid.parts == 2) pair[i + width] -= phase[1] * square;
    }
    if (projection)
    {
        double v = phase[0] * projection[i];
        if (grid.parts == 2) v -= phase[1] * projection[i + width];
        const double weighted = grid.weight * v;
        back[i] = add ? back[i] + weighted : weighted;
    }
}

// Build one real column of weighted squares per BvK translation.
__global__ void weighted_square(int n, const double* points, const double* o, double* squares)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= n) return;
    const size_t i = row + size_t(n) * blockIdx.y;
    squares[i] = o[i] * o[i] * points[4 * blockIdx.y + 3];
}

// Four real GEMMs implement the complex product. In the reverse pass
// either pair or psi receives the derivative with the conjugated factor.
void project_pairs(cublasHandle_t h, int n, int s, int p, int parts, double* pair, double* psi,
                   double* integral, bool reverse, bool ionic, double weight)
{
    const double one = 1.;
    const double zero = 0.;
    const double minus = -1.;
    const double twice = 2. * weight;
    const double negative = -twice;
    for (int a = 0; a < parts; ++a)
    {
        for (int b = 0; b < parts; ++b)
        {
            double* x = pair + size_t(a) * n * s;
            double* y = psi + size_t(b) * s * p;
            double* v = integral + size_t(a ^ b) * n * p;
            const bool subtract = a && b;
            const double* sign = subtract ? &minus : &one;
            const double* scale = subtract ? &negative : &twice;
            const double* beta = (ionic ? a : b) ? &one : &zero;
            cublasStatus_t status;
            if (!reverse)
            {
                status = cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, n, p, s, sign, x, n, y, s, &one, v, n);
            }
            else if (ionic)
            {
                status = cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, s, p, n, scale, x, n, v, n, beta, y, s);
            }
            else
            {
                status = cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, n, s, p, sign, v, n, y, s, beta, x, n);
            }
            if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("RI-RS transfer projection");
        }
    }
}

// The complementary field uses the reduced q panel. Short-range samples
// still carry their image separations for the virial.
void transfer_potential(const TransferPotential& split, cublasHandle_t h, int s, const TransferBatch& q,
                        const double* points, std::vector<double>* forces)
{
    if (!split.workspace) split.workspace = std::make_shared<Potential>();
    const double3 center = make_double3(split.center[0], split.center[1], split.center[2]);
    const size_t columns = size_t(q.aux) * q.parts;
    const int cols = dimension(columns);
    split.workspace->project(h, split.field, s, points, cols, q.scratch, split.owner,
                                    center, forces, split.atoms);
}
} // namespace

void transfer_batch(const TransferBatch* grids, int nq, cublasHandle_t h, int n, int s, int count, int m,
                       double* points, double* images, double* tables, double* phi, double* psi,
                       double* bars, double* mapping, int active, double* packed, bool reverse, bool ionic,
                       const TransferPotential* split, BvkPanel& panel)
{
    if (!n || !s || !nq) return;
    if (count == INT_MIN || nq < 0 || (ionic && !reverse))
    {
        throw std::invalid_argument("RI-RS invalid transfer batch");
    }
    const TransferBatch& grid = grids[0];
    const int p = grid.aux;
    if (count > 0)
    {
        const size_t image_columns = size_t(grid.shifts) * p;
        const int columns = dimension(image_columns);
        sample_batch(s, m, columns, count, points, images, tables, phi, psi, mapping);
    }
    else count = -count;

    const size_t ns = size_t(n) * s;
    const size_t sp = size_t(s) * p;
    double* o = grid.scratch + sp * grid.parts;
    double* back = o + ns * (1 + 2 * grid.parts);
    double* dphi = back + ns;
    const size_t blocks = (sp + 255) / 256;
    const bool mix = panel.columns != 0;
    const int kept = panel.sparse ? dimension(panel.order.size()) : grid.cells;
    if (mix)
    {
        const size_t translated = checked_product(ns, grid.cells);
        const size_t projected = checked_product(ns, panel.columns);
        panel.translations.reserve(translated);
        panel.projected.reserve(projected);
        if (panel.sparse && !reverse) sampling_clear(panel.translations.data, translated);
    }
    size_t offset = 0;
    for (int k = 0; k < nq; ++k)
    {
        const TransferBatch& q = grids[k];
        double* y = q.scratch;
        double* pair = y + sp * q.parts + ns;
        double* projection = mix ? panel.projected.data + offset : pair + ns * q.parts;
        offset += ns * q.parts;
        if (psi) fold_transfer<false><<<blocks, 256>>>(q, sp, psi, y, false);
        if (split && split[k].field.stride) transfer_potential(split[k], h, s, q, points, nullptr);
        if (reverse) project_pairs(h, n, s, p, q.parts, projection, y, q.integral, true, false, q.weight);
        const size_t pair_size = ns * q.parts;
        if (!mix && (!reverse || ionic)) sampling_clear(pair, pair_size);
    }
    if (ionic)
    {
        const size_t gradients = s + size_t(3) * count;
        const size_t orbital_size = size_t(s) * active;
        sampling_clear(bars, gradients);
        sampling_clear(dphi, orbital_size);
    }
    const size_t row_blocks = (size_t(n) + 255) / 256;
    const dim3 cols = sampling_grid(row_blocks, active);
    const dim3 rows(row_blocks, s);
    const double* indices = mapping ? mapping + m : nullptr;
    const double one = 1.;
    const double zero = 0.;
    // ionic_pairs scales d(phi) by four. Recover the XD multiplier
    // before the shared sample derivative applies that factor itself.
    const double density_factor = ionic ? .25 : 1.;
    if (mix && reverse) panel.mix(h, ns, grid.cells, true, one);
    // The sampled density for a translation carries only the mesh twist.
    // Distribute its square to each q, then contract the sum of adjoints.
    for (int index = 0; index < kept; ++index)
    {
        const int l = panel.sparse ? panel.order[index] : index;
        if (mix) back = panel.translations.data + ns * l;
        for (int part = 0; part < grid.components; ++part)
        {
            gather_translation<false><<<cols, 256>>>(grid, n, active, l, part, indices, packed);
            if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, n, s, active, &one, packed, n, phi, s, &zero, o, n))
            {
                throw std::runtime_error("RI-RS transfer AO sampling");
            }
            if (mix && !reverse) weighted_square<<<rows, 256>>>(n, points, o, back);
            for (int k = 0; !mix && k < nq; ++k)
            {
                const TransferBatch& q = grids[k];
                double* pair = q.scratch + sp * q.parts + ns;
                double* squares = !reverse || ionic ? pair : nullptr;
                double* projection = reverse ? pair + ns * q.parts : nullptr;
                const bool add = k > 0;
                pair_transfer<<<rows, 256>>>(q, n, s, l, points, o, squares, projection, back, add);
            }
            if (!reverse) continue;
            if (ionic)
            {
                ionic_pairs<<<rows, 256>>>(o, back, points, n, bars);
                if (cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, s, active, n, &one, o, n, packed, n, &one, dphi, s))
                {
                    throw std::runtime_error("RI-RS transfer AO derivative");
                }
            }
            else response<<<rows, 256>>>(o, back, points, n);
            if (grid.response)
            {
                if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, n, active, s, &density_factor, o, n, phi, s,
                                &zero, packed, n))
                {
                    throw std::runtime_error("RI-RS transfer AO response");
                }
                gather_translation<true><<<cols, 256>>>(grid, n, active, l, part, indices, packed);
            }
        }
    }
    if (mix && (!reverse || ionic))
    {
        // ionic_pairs overwrites each visited adjoint with 2*w*O^2.
        // Unvisited columns still hold inverse-transformed adjoints.
        if (panel.sparse && ionic)
        {
            for (int l = 0; l < grid.cells; ++l)
            {
                if (std::binary_search(panel.order.begin(), panel.order.end(), l)) continue;
                double* skipped = panel.translations.data + ns * l;
                sampling_clear(skipped, ns);
            }
        }
        const double square_scale = ionic ? .5 : 1.;
        panel.mix(h, ns, grid.cells, false, square_scale);
    }
    offset = 0;
    for (int k = 0; k < nq; ++k)
    {
        const TransferBatch& q = grids[k];
        double* y = q.scratch;
        double* pair = mix ? panel.projected.data + offset : y + sp * q.parts + ns;
        offset += ns * q.parts;
        if (!reverse || ionic) project_pairs(h, n, s, p, q.parts, pair, y, q.integral, reverse, ionic, q.weight);
        if (ionic)
        {
            if (split && split[k].field.stride) transfer_potential(split[k], h, s, q, points, split[k].forces);
            const bool add = k > 0;
            fold_transfer<true><<<blocks, 256>>>(q, sp, psi, y, add);
        }
    }
    if (ionic && count)
    {
        const size_t point_blocks = (size_t(s) + 127) / 128;
        const dim3 atoms = sampling_grid(point_blocks, count);
        double* gradients = bars + s;
        ionic_sample<false><<<atoms, 128>>>(points, s, images, tables, dphi, psi, gradients,
                                                  mapping, 1, s, count);
    }
    sampling_check("RI-RS transfer quadrature");
}
} // namespace rirs
