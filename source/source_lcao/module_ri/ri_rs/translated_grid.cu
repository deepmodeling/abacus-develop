#include "kernels.h"
#include "potential_modes_gpu.h"
#include <algorithm>
#include <climits>

namespace rirs
{
namespace
{
// A real DGEMM implements each complex product. Its transpose gives
// the conjugate product required by reverse integration.
__global__ void pack_modes(const double* modes, double* products, int s, int b, int pairs)
{
    const size_t j = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    const size_t pair = sample_column();
    const size_t plane = size_t(s) * b;
    if (j >= plane || pair >= pairs) return;
    const size_t i = j + j / s * s + pair * 4 * plane;
    const size_t input = j + pair * 2 * plane;
    const double re = modes[input];
    const double im = modes[input + plane];
    products[i] = re;
    products[i + s] = -im;
    products[i + 2 * plane] = im;
    products[i + 2 * plane + s] = re;
}

void contract_modes(cublasHandle_t h, int n, int s, int p, int count, double* projection,
                    double* potential, double* integral, bool reverse)
{
    if (!count || !p) return;
    const double one = 1.0;
    const double zero = 0.0;
    const size_t ns = size_t(n) * s;
    const size_t np = size_t(n) * p;
    const size_t sp = size_t(s) * p;
    if (reverse)
    {
        if (cublasDgemmStridedBatched(h, CUBLAS_OP_N, CUBLAS_OP_T, n, s, p, &one, integral, n, np,
                                      potential, s, sp, &zero, projection, n, ns, count))
            throw std::runtime_error("periodic adjoint contraction");
    }
    else if (cublasDgemmStridedBatched(h, CUBLAS_OP_N, CUBLAS_OP_N, n, p, s, &one, projection, n, ns,
                                       potential, s, sp, &one, integral, n, np, count))
        throw std::runtime_error("periodic quadrature contraction");
}

void sample_potential(const std::vector<double>& images, int width, int s, double* points,
                      double* tables, Buffer& image_tile, Buffer& psi)
{
    image_tile.load(images);
    const size_t elements = size_t(width) * s;
    psi.zero(elements);
    const size_t image_count = images.size() / 7;
    const int count = dimension(image_count);
    if (!count) return;
    const size_t blocks = (size_t(s) + 127) / 128;
    const dim3 grid = sampling_grid(blocks, count);
    const double* mapping = nullptr;
    sample_grid<<<grid, 128>>>(points, s, image_tile.data, tables, nullptr, psi.data, mapping, count, nullptr, 0);
    sampling_check("RI-RS periodic samples");
}

// Gather a row stripe before overwriting any physical columns in place.
template<bool restore>
__global__ void stripe(double* physical, double* ordered, const double* columns, int n, int rows, int count)
{
    const unsigned int j = sample_column();
    if (j >= count) return;
    const int k = columns ? int(columns[j]) : j;
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= rows) return;
    if (restore)
    {
        if (k >= 0) physical[i + size_t(n) * k] = ordered[i + size_t(rows) * j];
    }
    else ordered[i + size_t(rows) * j] = k < 0 ? 0 : physical[i + size_t(n) * k];
}

void transform_columns(cublasHandle_t h, int n, int p, int cells, int width, double* y, double* columns,
                       double* fourier, double* source, double* target, bool inverse)
{
    const int channels = p / cells;
    const double* gather = inverse ? nullptr : columns;
    const double* scatter = inverse ? columns : nullptr;
    for (int first = 0; first < n;)
    {
        const int remaining = n - first;
        const int rows = std::min(width, remaining);
        const size_t blocks = (size_t(rows) + 127) / 128;
        const dim3 shape = sampling_grid(blocks, p);
        double* panel = y + first;
        const int elements = rows * channels;
        stripe<false><<<shape, 128>>>(panel, source, gather, n, rows, p);
        transform(h, elements, cells, source, fourier, target, inverse);
        stripe<true><<<shape, 128>>>(panel, target, scatter, n, rows, p);
        first += rows;
    }
    sampling_check("RI-RS transform columns");
}

int points_per_tile(int n, int p, const TranslationGrid& grid, size_t defects, size_t max_columns,
                    int width, bool reverse, const FoldedPotential& field)
{
    const int cells = grid.cells;
    const ImageWorkspace images(grid, false);
    const size_t panels = size_t(reverse ? 3 : 2) * n;
    const size_t fixed = sampling_sum({checked_product(n, defects), size_t(2) * width * p, images.descriptors,
                                      grid.transform.size(), grid.inverse.size(), grid.ao.index.size(),
                                      grid.aux.index.size(), defects});
    const size_t per_point = sampling_sum({checked_product(panels, cells), max_columns,
                                          std::max<size_t>(p, field.offsite.cols), size_t(2) * p,
                                          4 * (size_t(cells) + 1), field.scratch()});
    // Bound the aggregate point workspace to 2.5 GiB even on an idle device.
    constexpr size_t workspace_bytes = size_t(2560) << 20;
    const size_t capacity = field.field ? workspace_bytes / sizeof(double) / per_point : 1024;
    const int largest = std::max({n, p, cells});
    const size_t row_cap = INT_MAX / largest;
    const int cap = std::min<size_t>({1024, row_cap, std::max<size_t>(capacity, 1)});
    return sampling_tile_points(fixed, per_point, cap);
}
} // namespace

void project_modes(cublasHandle_t h, int n, int s, int b, int cells, int real, double* modes,
                   double* basis, double* packed, double* matrix, bool transpose)
{
    contract_modes(h, n, s, b, real, modes, basis, matrix, transpose);
    const int pairs = (cells - real) / 2;
    if (!pairs) return;
    const size_t blocks = (size_t(s) * b + 255) / 256;
    const dim3 shape = sampling_grid(blocks, pairs);
    const double* complex_basis = basis + size_t(s) * b * real;
    pack_modes<<<shape, 256>>>(complex_basis, packed, s, b, pairs);
    sampling_check("RI-RS pack conjugate modes");
    double* complex_modes = modes + size_t(n) * s * real;
    double* complex_matrix = matrix + size_t(n) * b * real;
    const int rows = 2 * s;
    const int cols = 2 * b;
    contract_modes(h, n, rows, cols, pairs, complex_modes, packed, complex_matrix, transpose);
}

void PackedBasis::begin(cublasHandle_t h, int n, int cells, int width, const TranslationBasis& basis,
                        double* values, double* forward, double* source, double* target)
{
    matrix = values;
    p = dimension(basis.index.size());
    d = dimension(basis.defects.size());
    columns.load(basis.index);
    missing.load(basis.defects);
    if (d)
    {
        const size_t elements = size_t(n) * d;
        defects.reserve(elements);
        const size_t blocks = (size_t(n) + 127) / 128;
        const dim3 grid = sampling_grid(blocks, d);
        stripe<false><<<grid, 128>>>(matrix, defects.data, missing.data, n, n, d);
    }
    transform_columns(h, n, p, cells, width, matrix, columns.data, forward, source, target, false);
}

void PackedBasis::finish(cublasHandle_t h, int n, int cells, int width,
                         double* inverse, double* source, double* target)
{
    transform_columns(h, n, p, cells, width, matrix, columns.data, inverse, source, target, true);
    if (d)
    {
        const size_t blocks = (size_t(n) + 127) / 128;
        const dim3 grid = sampling_grid(blocks, d);
        stripe<true><<<grid, 128>>>(matrix, defects.data, missing.data, n, n, d);
    }
}

// The transpose projects coefficients onto the grid. Its adjoint adds
// weighted quadrature contributions to the very same coefficient columns.
void PeriodicProjection::contract(cublasHandle_t h, int n, int s, int cells, int real,
                                  const TranslationBasis& basis, int family, double* tables,
                                  PackedBasis& y, double* projection, bool transpose)
{
    const int b = basis.channels;
    const int ns = n * s;
    const int bs = b * s;
    if (!transpose) transform(h, ns, cells, projection, forward.data, modes.data, false);
    sample_potential(basis.images[family], y.p, s, points.data, tables, images, psi);
    if (&basis == aux) field.project(h, field.ideal, s, points.data, -1, forward.data, psi.data, 1.0);
    transform(h, bs, cells, psi.data, forward.data, transformed.data, false);
    project_modes(h, n, s, b, cells, real, modes.data, transformed.data, packed.data, y.matrix, transpose);
    if (transpose) transform(h, ns, cells, modes.data, inverse.data, projection, true);
    if (!y.d) return;
    const int all = s * cells;
    const double one = 1.0;
    sample_potential(basis.defect_images, y.d, all, translated.data, tables, images, psi);
    if (&basis == aux)
    {
        const int cols = field.offsite.cols;
        const size_t elements = size_t(s) * cols;
        transformed.reserve(elements);
        field.project(h, field.offsite, s, points.data, -1, forward.data, transformed.data, 0.0);
        const int blocks = (s + 127) / 128;
        const dim3 grid = sampling_grid(blocks, cols);
        offsite_columns<false><<<grid, 128>>>(s, cells, y.d, psi.data, transformed.data);
        sampling_check("RI-RS off-site columns");
    }
    if (transpose)
    {
        if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, n, all, y.d, &one, y.defects.data, n,
                        psi.data, all, &one, projection, n))
            throw std::runtime_error("off-site basis projection");
    }
    else if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, n, y.d, all, &one, projection, n,
                         psi.data, all, &one, y.defects.data, n))
        throw std::runtime_error("off-site basis contraction");
}

void PeriodicProjection::sample_pairs(cublasHandle_t h, int n, int s, const TranslationGrid& grid,
                                     int family, size_t first, double* tables, PackedBasis& density,
                                     PackedBasis& potential, double* ao, double* adjoint, double* weight_gradients)
{
    const int cells = grid.cells;
    const int real = grid.self_conjugate;
    const int all = s * cells;
    const Sublattice& group = grid.sublattices[family];
    const size_t origin_size = size_t(4) * s;
    const size_t full_size = origin_size * cells;
    std::vector<double> origin(origin_size);
    std::vector<double> translated_points(full_size);
    for (int j = 0; j < s; ++j)
    {
        const int index = group.kept[first + j];
        const double* offset = grid.offsets[group.type].data() + size_t(3) * index;
        for (int i = 0; i < 3; ++i) origin[4 * j + i] = group.origin[i] + offset[i];
        for (int r = 0; r < cells; ++r)
        {
            const SiteSamples& site = group.sites[r];
            if (site.center.empty()) continue;
            double* q = translated_points.data() + size_t(4) * (j + size_t(s) * r);
            for (int i = 0; i < 3; ++i) q[i] = site.center[i] + offset[i];
            q[3] = site.weights[index];
        }
    }
    points.load(origin);
    translated.load(translated_points);
    contract(h, n, s, cells, real, grid.ao, family, tables, density, ao, true);
    if (adjoint) contract(h, n, s, cells, real, grid.aux, family, tables, potential, adjoint, true);

    // Keep the launch y dimension in range for many translations.
    const size_t blocks = (size_t(n) + 255) / 256;
    constexpr int max_rows = 65535;
    for (size_t j = 0; j < size_t(all); j += max_rows)
    {
        const size_t remaining = all - j;
        const int count = std::min<size_t>(max_rows, remaining);
        const dim3 tile(blocks, count);
        double* o = ao + j * n;
        const double* q = translated.data + 4 * j;
        if (weight_gradients)
        {
            double* a = adjoint + j * n;
            double* dw = weight_gradients + j;
            ionic_pairs<<<tile, 256>>>(o, a, q, n, dw);
        }
        else if (adjoint)
        {
            const double* a = adjoint + j * n;
            response<<<tile, 256>>>(o, a, q, n);
        }
        else square<<<tile, 256>>>(o, q, n);
        sampling_check("RI-RS periodic pairs");
    }
}

void periodic_integrate(cublasHandle_t h, int n, int m, int p, double* xd, double* rhs,
                        double* tables, const TranslationGrid& grid, bool reverse)
{
    const int cells = grid.cells;
    const int real = grid.self_conjugate;
    const int channels = std::max(m, p);
    const int stripe_cap = INT_MAX / channels;
    const int width = std::min({n, 256, stripe_cap});
    const size_t aux_count = grid.aux.defects.size();
    const size_t ao_count = grid.ao.defects.size();
    const size_t defects = aux_count + size_t(reverse ? 2 : 1) * ao_count;
    const size_t max_columns = std::max<size_t>({size_t(channels), aux_count * cells, ao_count * cells});
    PeriodicProjection op;
    op.field.init(grid, false, true);
    const int limit = points_per_tile(n, channels, grid, defects, max_columns, width, reverse, op.field);
    const size_t panel = size_t(n) * limit * cells;
    const size_t stripe_size = size_t(width) * channels;
    const size_t samples = std::max(panel, stripe_size);
    const size_t psi_size = size_t(limit) * max_columns;
    const size_t transformed_size = size_t(limit) * std::max(channels, op.field.offsite.cols);
    const size_t packed_size = size_t(2) * limit * channels;
    op.field.reserve(limit);
    if (grid.potential) op.aux = &grid.aux;
    Buffer projection;
    Buffer adjoint;
    projection.reserve(samples);
    if (reverse) adjoint.reserve(panel);
    op.forward.load(grid.transform);
    op.inverse.load(grid.inverse);
    op.modes.reserve(samples);
    op.psi.reserve(psi_size);
    op.transformed.reserve(transformed_size);
    op.packed.reserve(packed_size);
    PackedBasis density;
    PackedBasis potential;
    PackedBasis back;
    double* auxiliary = reverse ? xd + size_t(n) * m : rhs;
    density.begin(h, n, cells, width, grid.ao, xd, op.forward.data, projection.data, op.modes.data);
    potential.begin(h, n, cells, width, grid.aux, auxiliary, op.forward.data, projection.data, op.modes.data);
    if (reverse) back.begin(h, n, cells, width, grid.ao, rhs, op.forward.data, projection.data, op.modes.data);
    PackedBasis& out = reverse ? back : potential;
    const TranslationBasis& basis = reverse ? grid.ao : grid.aux;
    const int families = dimension(grid.sublattices.size());
    for (int k = 0; k < families; ++k)
    {
        const Sublattice& group = grid.sublattices[k];
        for (size_t first = 0; first < group.kept.size(); first += limit)
        {
            const size_t remaining = group.kept.size() - first;
            const int s = std::min<size_t>(limit, remaining);
            op.sample_pairs(h, n, s, grid, k, first, tables, density, potential, projection.data, adjoint.data, nullptr);
            op.contract(h, n, s, cells, real, basis, k, tables, out, projection.data, false);
        }
    }
    out.finish(h, n, cells, width, op.inverse.data, projection.data, op.modes.data);
    if (cudaGetLastError() != cudaSuccess || cudaDeviceSynchronize() != cudaSuccess)
        throw std::runtime_error("periodic grid sampling");
}
} // namespace rirs
