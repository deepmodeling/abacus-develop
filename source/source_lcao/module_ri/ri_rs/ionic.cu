#include "kernels.h"
#include "becke_grid_gpu.h"
#include "potential_modes_gpu.h"
#include <algorithm>
#include <climits>

namespace rirs
{
namespace
{
// For a real-space column B and its derivative C, the site scalar product
// is diag(U C_modes^T B_modes U^T), with U the inverse real DFT.
// Keep the full small matrix until reconstruction. A trace loses site forces.
void site_products(cublasHandle_t h, int cells, int rows, const double* left, int ld_left,
                   const double* right, size_t ld_right, double sign, double* sum)
{
    const double one = 1.0;
    if (ld_right > INT_MAX)
    {
        // Keep each complete dot product when only the column stride is wide.
        for (int j = 0; j < cells; ++j)
        {
            const double* column = right + size_t(j) * ld_right;
            double* out = sum + size_t(j) * cells;
            if (cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, cells, 1, rows, &sign,
                            left, ld_left, column, rows, &one, out, cells))
                throw std::runtime_error("site force column product");
        }
        return;
    }
    const int ld = static_cast<int>(ld_right);
    if (cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, cells, cells, rows, &sign,
                    left, ld_left, right, ld, &one, sum, cells))
        throw std::runtime_error("site force product");
}

void gradient_modes(cublasHandle_t h, int n, int s, int b, int cells, int real, int width,
                    const TranslationBasis& basis, const PackedBasis& y, int k,
                    double* weighted, double* derivative, double* packed, double* scratch, double* sum)
{
    const double one = 1.0;
    const double zero = 0.0;
    const int pairs = (cells - real) / 2;
    const size_t entries = size_t(cells) * cells;
    const int ns = n * s;
    const size_t sb = size_t(s) * b;
    const size_t nb = size_t(n) * b;
    project_modes(h, n, s, b, cells, real, scratch, derivative, packed, y.matrix, true);
    // Motion of the integration center is opposite to motion of a basis.
    double* center_sum = sum + k * entries;
    site_products(h, cells, ns, scratch, ns, weighted, ns, -1.0, center_sum);

    // Split at family boundaries only for the final site sums.
    for (int j = 0; j < b;)
    {
        const int remaining = b - j;
        const int w = std::min(width, remaining);
        const int nw = n * w;
        const double* panel = derivative + size_t(s) * j;
        if (cublasDgemmStridedBatched(h, CUBLAS_OP_N, CUBLAS_OP_N, n, w, s, &one, weighted, n, ns,
                                      panel, s, sb, &zero, scratch, n, nw, real))
            throw std::runtime_error("real force modes");
        if (pairs)
        {
            const int rows = 2 * s;
            const double* complex_weights = weighted + size_t(ns) * real;
            const size_t weight_stride = size_t(2) * ns;
            const size_t block_stride = 4 * sb;
            const size_t output_stride = size_t(2) * nw;
            for (int part = 0; part < 2; ++part)
            {
                const double* block = packed + size_t(rows) * (j + size_t(b) * part);
                double* out = scratch + size_t(nw) * (real + part);
                if (cublasDgemmStridedBatched(h, CUBLAS_OP_N, CUBLAS_OP_N, n, w, rows, &one,
                                              complex_weights, n, weight_stride, block, rows, block_stride,
                                              &zero, out, n, output_stride, pairs))
                    throw std::runtime_error("paired force modes");
            }
        }
        const int last = j + w;
        for (size_t f = 0; f + 1 < basis.first.size(); ++f)
        {
            const int begin = std::max(j, basis.first[f]);
            const int end = std::min(last, basis.first[f + 1]);
            if (begin >= end) continue;
            const int rows = n * (end - begin);
            const double* left = scratch + size_t(n) * (begin - j);
            const double* right = y.matrix + size_t(n) * begin;
            double* site_sum = sum + f * entries;
            site_products(h, cells, rows, left, nw, right, nb, 1.0, site_sum);
        }
        j = last;
    }
}

// The image adjoint for shift r is sum_t weighted(t)^T y(t+r).
// Transform conj(weighted_hat) * y_hat back before multiplying by the
// image separation, which need not be a minimum-image vector.
void strain_projection(cublasHandle_t h, int n, int s, int cells, int real, int b,
                       const double* y, PeriodicProjection& op)
{
    const int pairs = (cells - real) / 2;
    const double one = 1.0;
    const double zero = 0.0;
    const double minus = -1.0;
    const size_t ns = size_t(n) * s;
    const size_t nb = size_t(n) * b;
    const int sb = s * b;
    const double* w = op.modes.data;
    double* c = op.transformed.data;
    if (cublasDgemmStridedBatched(h, CUBLAS_OP_T, CUBLAS_OP_N, s, b, n, &one,
                                  w, n, ns, y, n, nb, &zero, c, s, sb, real))
        throw std::runtime_error("real strain modes");
    if (pairs)
    {
        w += real * ns;
        y += real * nb;
        c += size_t(real) * sb;
        const size_t weight_stride = 2 * ns;
        const size_t column_stride = 2 * nb;
        const size_t output_stride = size_t(2) * sb;
        const double* imag = w + ns;
        for (int part = 0; part < 2; ++part)
        {
            const double* sign = part ? &minus : &one;
            const double* left = y + part * nb;
            const double* right = y + (1 - part) * nb;
            double* out = c + size_t(part) * sb;
            if (cublasDgemmStridedBatched(h, CUBLAS_OP_T, CUBLAS_OP_N, s, b, n, &one, w, n, weight_stride,
                                          left, n, column_stride, &zero, out, s, output_stride, pairs)
                || cublasDgemmStridedBatched(h, CUBLAS_OP_T, CUBLAS_OP_N, s, b, n, sign, imag, n, weight_stride,
                                             right, n, column_stride, &one, out, s, output_stride, pairs))
                throw std::runtime_error("paired strain modes");
        }
    }
    transform(h, sb, cells, op.transformed.data, op.inverse.data, op.psi.data, true);
}

void ionic_projection(cublasHandle_t h, int n, int s, int k, int limit, const TranslationGrid& grid,
                      const TranslationBasis& basis, const PackedBasis& y, double* tables,
                      PeriodicProjection& op, double* values, double* gradients, double* displaced,
                      double* moments, double* images)
{
    const int cells = grid.cells;
    const int all = cells * s;
    const int b = basis.channels;
    const int ns = n * s;
    const int bs = b * s;
    const size_t stride = size_t(cells) * cells * grid.sublattices.size();
    const size_t block_size = size_t(b) * cells * s;
    const bool split = &basis == op.aux;
    const Sublattice& group = grid.sublattices[k];
    const double3 center = make_double3(group.origin[0], group.origin[1], group.origin[2]);
    FoldedPotential& field = op.field;
    const double* mapping = nullptr;
    const double one = 1.0;
    if (y.d)
    {
        // Each off-lattice site owns s points, even on a partially filled tile.
        const double zero = 0.0;
        if (cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, all, y.d, n, &one, values, n,
                        y.defects.data, n, &zero, op.psi.data, all))
            throw std::runtime_error("off-site ionic adjoint");
        op.images.load(basis.defect_images);
        const int count = dimension(basis.image_atoms.size());
        if (count)
        {
            const size_t blocks = (size_t(all) + 127) / 128;
            const dim3 tile = sampling_grid(blocks, count);
            ionic_sample<false, false><<<tile, 128>>>(op.translated.data, all, op.images.data, tables,
                                                     nullptr, op.psi.data, displaced, mapping, cells, s, count);
            sampling_check("RI-RS displaced ionic samples");
        }
        if (split)
        {
            const int cols = field.offsite.cols;
            const size_t elements = size_t(s) * cols;
            op.transformed.reserve(elements);
            const dim3 columns = sampling_grid(1, cols);
            for (int axis = 0; axis < 3; ++axis)
            {
                field.project(h, field.offsite, s, op.points.data, axis, op.forward.data, op.transformed.data, 0.0);
                fold_gradient<<<columns, 128>>>(s, y.d, cells, op.transformed.data, op.psi.data,
                                                op.points.data, center, field.offsite.columns.data,
                                                field.owners.data, axis, field.force.data, field.stress.data);
            }
            if (images)
            {
                const int blocks = (s + 127) / 128;
                const dim3 tile = sampling_grid(blocks, cols);
                offsite_columns<true><<<tile, 128>>>(s, cells, y.d, op.psi.data, op.transformed.data);
                field.accumulate(h, field.offsite, s, op.points.data, op.forward.data, op.transformed.data);
            }
        }
    }
    transform(h, ns, cells, values, op.forward.data, op.modes.data, false);
    op.images.load(basis.images[k]);
    const size_t image_count = basis.images[k].size() / 7;
    const int count = dimension(image_count);
    if (!count && !split) return;
    dim3 tile;
    if (count)
    {
        const size_t blocks = (size_t(s) + 127) / 128;
        tile = sampling_grid(blocks, count);
    }
    if (images)
    {
        strain_projection(h, n, s, cells, grid.self_conjugate, b, y.matrix, op);
        if (count)
            ionic_sample<false, false><<<tile, 128>>>(op.points.data, s, op.images.data, tables, nullptr,
                                                     op.psi.data, images, mapping, 1, s, count);
        if (split) field.accumulate(h, field.ideal, s, op.points.data, op.forward.data, op.psi.data);
    }
    const size_t gradient_size = checked_product(3, block_size);
    sampling_clear(gradients, gradient_size);
    if (count)
        ionic_sample<true, false><<<tile, 128>>>(op.points.data, s, op.images.data, tables, nullptr,
                                                nullptr, gradients, mapping, 1, block_size, count);
    sampling_check("RI-RS periodic ionic samples");
    for (int axis = 0; axis < 3; ++axis)
    {
        double* out = gradients + axis * block_size;
        if (split)
        {
            const int cols = field.ideal.cols;
            field.project(h, field.ideal, s, op.points.data, axis, op.forward.data, op.transformed.data, 0.0);
            if (images)
            {
                const dim3 columns = sampling_grid(1, cols);
                mode_offset<<<columns, 128>>>(s, cols, op.transformed.data, op.psi.data,
                                              op.points.data, center, axis, field.stress.data);
            }
            const int elements = dimension(block_size);
            if (cublasDaxpy(h, elements, &one, op.transformed.data, 1, out, 1))
                throw std::runtime_error("RI-RS periodic gradient");
        }
        transform(h, bs, cells, out, op.forward.data, op.transformed.data, false);
        double* axis_moments = moments + axis * stride;
        gradient_modes(h, n, s, b, cells, grid.self_conjugate, limit, basis, y, k,
                       op.modes.data, op.transformed.data, op.packed.data, values, axis_moments);
    }
}

void image_virial(double* strain, const double* grad, const double* image, const double* center)
{
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            strain[3 * i + j] += grad[i] * (image[j] - center[j]);
}

void periodic_strain(const std::vector<double>& images, const Sublattice& group,
                     const double* gradients, double* strain)
{
    if (images.empty()) return;
    const size_t count = images.size() / 7;
    const size_t elements = 3 * count;
    const size_t bytes = elements * sizeof(double);
    std::vector<double> host(elements);
    if (cudaMemcpy(host.data(), gradients, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("periodic image gradients");
    for (size_t i = 0; i < count; ++i)
    {
        const double* grad = host.data() + 3 * i;
        const double* image = images.data() + 7 * i;
        image_virial(strain, grad, image, group.origin.data());
    }
}

void displaced_forces(const TranslationBasis& basis, const Sublattice& group,
                      const double* gradients, double* forces, double* strain)
{
    if (basis.image_atoms.empty()) return;
    const size_t cells = group.sites.size();
    const size_t elements = 3 * cells * basis.image_atoms.size();
    const size_t bytes = elements * sizeof(double);
    std::vector<double> host(elements);
    if (cudaMemcpy(host.data(), gradients, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("displaced forces");
    for (size_t image = 0; image < basis.image_atoms.size(); ++image)
    {
        const double* position = basis.defect_images.data() + 7 * image;
        for (size_t t = 0; t < cells; ++t)
        {
            const int atom = group.sites[t].atom;
            if (atom < 0) continue;
            const double* grad = host.data() + 3 * (image * cells + t);
            if (strain) image_virial(strain, grad, position, group.sites[t].center.data());
            for (int axis = 0; axis < 3; ++axis)
            {
                forces[size_t(3) * basis.image_atoms[image] + axis] += grad[axis];
                forces[size_t(3) * atom + axis] -= grad[axis];
            }
        }
    }
}

void reconstruct_forces(const TranslationGrid& grid, const double* moments, double* forces)
{
    const int cells = grid.cells;
    const int families = dimension(grid.sublattices.size());
    const size_t elements = size_t(3) * families * cells * cells;
    const size_t bytes = elements * sizeof(double);
    std::vector<double> host(elements);
    if (cudaMemcpy(host.data(), moments, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("periodic force moments");
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int k = 0; k < families; ++k)
        {
            const double* sums = host.data() + (size_t(axis) * families + k) * cells * cells;
            for (int t = 0; t < cells; ++t)
            {
                const int atom = grid.sublattices[k].sites[t].atom;
                if (atom < 0) continue;
                long double value = 0.0;
                for (int j = 0; j < cells; ++j)
                    for (int i = 0; i < cells; ++i)
                        value += sums[i + size_t(j) * cells] * grid.inverse[t + size_t(i) * cells]
                                 * grid.inverse[t + size_t(j) * cells];
                forces[size_t(3) * atom + axis] += value;
            }
        }
    }
}
} // namespace

void periodic_response(cublasHandle_t h, int n, int m, int p, double* xd, double* tables,
                          TranslationGrid& grid, double* forces, double* strain, const BeckeGrid* becke)
{
    const int cells = grid.cells;
    const int channels = std::max(m, p);
    const int stripe_cap = INT_MAX / channels;
    const int width = std::min({n, 128, stripe_cap});
    const size_t defects = grid.aux.defects.size() + grid.ao.defects.size();
    const size_t images = grid.aux.image_atoms.size() + grid.ao.image_atoms.size();
    const size_t max_columns = std::max({size_t(channels), grid.aux.defects.size() * cells,
                                         grid.ao.defects.size() * cells});
    const bool stress = strain != nullptr;
    const ImageWorkspace workspace(grid, stress);
    size_t partition_size = 0;
    if (becke)
        for (const std::vector<double>& family : becke->families)
            partition_size = std::max(partition_size, family.size());
    const size_t components = becke ? 3 * becke->atoms + (strain ? 9 : 0) : 0;
    PeriodicProjection op;
    op.field.init(grid, stress, true);
    const int transformed = std::max(channels, op.field.offsite.cols);
    const size_t axes = size_t(3) * cells;
    const size_t moment_stride = axes * cells;
    const size_t displaced_size = checked_product(axes, images);
    const size_t moment_size = checked_product(moment_stride, grid.sublattices.size());
    const size_t fixed = sampling_sum({checked_product(n, defects), size_t(2) * width * channels,
                                       grid.transform.size(), grid.inverse.size(), grid.ao.index.size(),
                                       grid.aux.index.size(), partition_size, components, defects,
                                       workspace.descriptors, workspace.gradients, displaced_size,
                                       moment_size, size_t(cells)});
    const size_t rows = size_t(3) * n;
    const size_t per_point = sampling_sum({checked_product(rows, cells), max_columns, size_t(5) * channels,
                                           size_t(transformed), size_t(5) * cells + 4, op.field.scratch()});
    const int max_extent = std::max({n, channels, cells});
    const int row_cap = INT_MAX / max_extent;
    const int cap = std::min(128, row_cap);
    const int limit = sampling_tile_points(fixed, per_point, cap);
    const size_t panel = size_t(n) * limit * cells;
    const size_t stripe_size = size_t(width) * channels;
    const size_t samples = std::max(panel, stripe_size);
    const size_t gradient_size = size_t(3) * limit * channels;
    const size_t psi_size = size_t(limit) * max_columns;
    const size_t transformed_size = size_t(limit) * transformed;
    op.field.reserve(limit);
    if (grid.potential) op.aux = &grid.aux;
    Buffer ao;
    Buffer aux;
    Buffer gradient;
    Buffer offsite;
    Buffer moments;
    Buffer weights;
    Buffer image_gradients;
    image_gradients.reserve(workspace.gradients);
    op.images.reserve(workspace.descriptors);
    ao.reserve(samples);
    aux.reserve(panel);
    gradient.reserve(gradient_size);
    moments.zero(moment_size);
    op.forward.load(grid.transform);
    op.inverse.load(grid.inverse);
    op.modes.reserve(samples);
    op.psi.reserve(psi_size);
    op.transformed.reserve(transformed_size);

    // Keep partition neighbors and derivatives after the last complex column.
    const size_t paired = size_t(2) * limit * (channels / cells) * (cells - grid.self_conjugate);
    const size_t packed_size = sampling_sum({paired, partition_size, components});
    op.packed.reserve(packed_size);
    double* neighbors = becke ? op.packed.data + paired : nullptr;
    double* derivative = becke ? neighbors + partition_size : nullptr;
    if (becke) sampling_clear(derivative, components);
    PackedBasis density;
    PackedBasis potential;
    double* v = xd + size_t(n) * m;
    density.begin(h, n, cells, width, grid.ao, xd, op.forward.data, ao.data, op.modes.data);
    potential.begin(h, n, cells, width, grid.aux, v, op.forward.data, ao.data, op.modes.data);
    const int families = dimension(grid.sublattices.size());
    for (int k = 0; k < families; ++k)
    {
        Sublattice& group = grid.sublattices[k];
        if (becke)
        {
            const std::vector<double>& family = becke->families[k];
            const size_t bytes = family.size() * sizeof(double);
            if (cudaMemcpy(neighbors, family.data(), bytes, cudaMemcpyHostToDevice) != cudaSuccess)
                throw std::runtime_error("RI-RS partition image upload");
        }
        if (grid.potential && potential.d)
        {
            std::vector<double> owners;
            for (const SiteSamples& site : group.sites) owners.push_back(site.atom);
            op.field.owners.load(owners);
        }
        offsite.zero(displaced_size);
        const size_t offset = 3 * (grid.ao.images[k].size() / 7);
        const size_t count = offset + 3 * (grid.aux.images[k].size() / 7);
        if (strain) image_gradients.zero(count);
        double* auxiliary = image_gradients.data ? image_gradients.data + offset : nullptr;
        double* displaced = images ? offsite.data + axes * grid.ao.image_atoms.size() : nullptr;
        for (size_t first = 0; first < group.kept.size(); first += limit)
        {
            const size_t remaining = group.kept.size() - first;
            const int s = std::min<size_t>(limit, remaining);
            const int all = cells * s;
            weights.zero(all);
            op.sample_pairs(h, n, s, grid, k, first, tables, density, potential, ao.data, aux.data, weights.data);
            ionic_projection(h, n, s, k, limit, grid, grid.ao, density, tables, op, ao.data, gradient.data,
                             offsite.data, moments.data, image_gradients.data);
            ionic_projection(h, n, s, k, limit, grid, grid.aux, potential, tables, op, aux.data, gradient.data,
                             displaced, moments.data, auxiliary);
            if (becke)
            {
                const int stress_offset = strain ? 3 * becke->atoms : 0;
                becke_points<true><<<all, 128>>>(becke->radius, s, stress_offset, neighbors,
                                                op.translated.data, weights.data, derivative);
                sampling_check("RI-RS periodic partition");
                continue;
            }
            std::vector<double> dw(all);
            const size_t bytes = size_t(all) * sizeof(double);
            if (cudaMemcpy(dw.data(), weights.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
                throw std::runtime_error("quadrature weight adjoint");
            for (int t = 0; t < cells; ++t)
            {
                if (group.sites[t].atom < 0) continue;
                for (int j = 0; j < s; ++j)
                    group.sites[t].weights[group.kept[first + j]] *= dw[t * s + j];
            }
        }
        displaced_forces(grid.ao, group, offsite.data, forces, strain);
        displaced_forces(grid.aux, group, displaced, forces, strain);
        if (strain)
        {
            periodic_strain(grid.ao.images[k], group, image_gradients.data, strain);
            periodic_strain(grid.aux.images[k], group, auxiliary, strain);
        }
    }
    reconstruct_forces(grid, moments.data, forces);
    if (becke) finish_becke(*becke, derivative, forces, strain);
    const bool has_offsite = op.field.offsite.b != 0;
    op.field.finish(forces, strain, has_offsite);
    sampling_check("RI-RS periodic response");
}
} // namespace rirs
