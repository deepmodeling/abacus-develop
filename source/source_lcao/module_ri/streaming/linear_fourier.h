#ifndef ABACUS_RIRS_LINEAR_FOURIER_H
#define ABACUS_RIRS_LINEAR_FOURIER_H

#include "fourier.h"
#include "linear_plan.h"
#include <dlfcn.h>

namespace rirs
{
namespace linear
{
// Sparse neighbor-block metric storage for locally-owned blocks g.
// blocks[local_g][k] holds the column-major p_g x p_h matrix for h = layout.q_nbrs[g][k].
typedef std::vector<std::vector<Row>> SparseBlocks;

inline int pair_shift(int cell_a, int cell_b, const TranslationGrid& grid)
{
    const int plane = grid.nx * grid.ny;
    return distributed::periodic_index(cell_a % grid.nx - cell_b % grid.nx,
                                       cell_a / grid.nx % grid.ny - cell_b / grid.nx % grid.ny,
                                       cell_a / plane - cell_b / plane, grid);
}

inline Row assemble_sparse_modes(const Geometry& g, const TranslationGrid& grid,
                                 const distributed::FourierModes& modes, cublasHandle_t handle,
                                 Buffer& coefficients, const LinearLayout& layout,
                                 SparseBlocks* v_out, const SparseBlocks* adjoint,
                                 bool transpose, Buffer& panel)
{
    const int nat = static_cast<int>(g.type.size());
    const int channels = modes.channels;
    const size_t pairs = size_t(channels) * channels;
    const int width = dimension(2 * modes.modes.size());
    const int nlocal = static_cast<int>(layout.local_blocks.size());
    Row result(adjoint && !transpose ? size_t(3) * nat : 0);
    Buffer phase;
    phase.load(modes.phase);
    constexpr int tile = 4;
    panel.reserve(size_t(tile) * pairs);
    Row host(size_t(tile) * pairs);
    const int first_axis = transpose ? 3 : 0;
    const int end_axis = transpose ? 4 : (adjoint ? 3 : 1);

    for (int axis = first_axis; axis < end_axis; ++axis)
    {
        for (size_t offset = 0; offset < size_t(grid.cells); offset += tile)
        {
            const int first = static_cast<int>(offset);
            const int count = std::min(tile, grid.cells - first);
            if (transpose)
            {
                std::fill_n(host.data(), size_t(count) * pairs, 0.0);
                for (int lg = 0; lg < nlocal; ++lg)
                {
                    const int blk_g = layout.local_blocks[lg];
                    const BlockInfo& info_g = layout.blocks[blk_g];
                    const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
                    for (size_t k = 0; k < nbrs.size(); ++k)
                    {
                        const int blk_h = nbrs[k];
                        const BlockInfo& info_h = layout.blocks[blk_h];
                        const Row& mat = (*adjoint)[lg][k];
                        const int ld = info_g.ncols;
                        for (size_t ia = 0; ia < info_g.atoms.size(); ++ia)
                        {
                            const int a = info_g.atoms[ia];
                            const int na = g.naux(a);
                            const int ca = modes.offset[a];
                            const int ra = info_g.col_off[ia];
                            for (size_t ib = 0; ib < info_h.atoms.size(); ++ib)
                            {
                                const int b = info_h.atoms[ib];
                                const int shift = pair_shift(modes.cell[a], modes.cell[b], grid) - first;
                                if (shift < 0 || shift >= count) continue;
                                const int nb = g.naux(b);
                                const int cb = modes.offset[b];
                                const int rb = info_h.col_off[ib];
                                for (int j = 0; j < nb; ++j)
                                {
                                    const double* src = mat.data() + ra + size_t(rb + j) * ld;
                                    double* dst = host.data() + size_t(shift) * pairs + ca
                                                  + size_t(cb + j) * channels;
                                    for (int i = 0; i < na; ++i) dst[i] += src[i];
                                }
                            }
                        }
                    }
                }
                sum_blocks(host.data(), size_t(count) * pairs);
                distributed::upload(panel.data, host.data(), size_t(count) * pairs);
                const double beta = first ? 1.0 : 0.0;
                const double* phases = phase.data + size_t(first) * width;
                distributed::project_pairs(handle, CUBLAS_OP_T, pairs, width, count, panel.data,
                                           phases, width, beta, coefficients.data);
                continue;
            }
            const double* source = coefficients.data + size_t(axis) * width * pairs;
            const double* phases = phase.data + size_t(first) * width;
            distributed::project_pairs(handle, CUBLAS_OP_N, pairs, count, width, source,
                                       phases, width, 0.0, panel.data);
            distributed::download(host.data(), panel.data, size_t(count) * pairs);
            sum_blocks(host.data(), size_t(count) * pairs);

            #pragma omp parallel for schedule(dynamic)
            for (int lg = 0; lg < nlocal; ++lg)
            {
                const int blk_g = layout.local_blocks[lg];
                const BlockInfo& info_g = layout.blocks[blk_g];
                const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
                const int ld = info_g.ncols;
                for (size_t ia = 0; ia < info_g.atoms.size(); ++ia)
                {
                    const int a = info_g.atoms[ia];
                    const int na = g.naux(a);
                    const int ca = modes.offset[a];
                    const int ra = info_g.col_off[ia];
                    double sum = 0.0;
                    for (size_t k = 0; k < nbrs.size(); ++k)
                    {
                        const int blk_h = nbrs[k];
                        const BlockInfo& info_h = layout.blocks[blk_h];
                        for (size_t ib = 0; ib < info_h.atoms.size(); ++ib)
                        {
                            const int b = info_h.atoms[ib];
                            const int shift = pair_shift(modes.cell[a], modes.cell[b], grid) - first;
                            if (shift < 0 || shift >= count) continue;
                            const int nb = g.naux(b);
                            const int cb = modes.offset[b];
                            const int rb = info_h.col_off[ib];
                            if (adjoint)
                            {
                                const Row& mat = (*adjoint)[lg][k];
                                for (int j = 0; j < nb; ++j)
                                {
                                    const double* adj = mat.data() + ra + size_t(rb + j) * ld;
                                    const double* val = host.data() + size_t(shift) * pairs + ca
                                                        + size_t(cb + j) * channels;
                                    for (int i = 0; i < na; ++i) sum += adj[i] * val[i];
                                }
                            }
                            else
                            {
                                Row& out = (*v_out)[lg][k];
                                for (int j = 0; j < nb; ++j)
                                {
                                    const double* val = host.data() + size_t(shift) * pairs + ca
                                                        + size_t(cb + j) * channels;
                                    double* dst = out.data() + ra + size_t(rb + j) * ld;
                                    std::copy_n(val, na, dst);
                                }
                            }
                        }
                    }
                    if (adjoint) result[size_t(3) * a + axis] += 2.0 * sum;
                }
            }
        }
    }
    return result;
}

template<class CV, class Cell>
Row sparse_fourier(CV& cv, const Cell& cell, const LinearLayout& layout,
                   SparseBlocks* v_out, const SparseBlocks* adjoint,
                   bool strain, RadialTable& table)
{
    Geometry g(cell, cv);
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis = cv.raw_basis(false);
    const Point origin;
    const GammaWaves waves = table.sample(basis, g.lattice, origin, true);
    const GammaProjector pack(waves, table.radial, cell.omega, table.split, strain, true, basis);
    const int nat = cell.nat;
    for (int a = 0; a < nat; ++a)
    {
        g.images.push_back({a, {0, 0, 0}});
        const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        g.centers.push_back(center);
    }

    const int nlocal = static_cast<int>(layout.local_blocks.size());
    if (v_out)
    {
        v_out->resize(nlocal);
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const int rows = layout.blocks[blk_g].ncols;
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            (*v_out)[lg].resize(nbrs.size());
            for (size_t k = 0; k < nbrs.size(); ++k)
            {
                const int cols = layout.blocks[nbrs[k]].ncols;
                (*v_out)[lg][k].assign(size_t(rows) * cols, 0.0);
            }
        }
    }

    const double begin = grid_seconds();
    const int stride = pack.stride();
    const int nf = dimension(3 * size_t(nat));
    QuadratureLibrary workspace;
    workspace.open(std::getenv("RIRS_LIB"));
    void* library = workspace.lib.get();
    cublasHandle_t h = workspace.handle;

    const std::function<void(Row&, const Point&, int, int)> describe =
        [&](Row& descriptors, const Point& c, int a, int l) {
            const int ch = pack.initial[g.type[a]] + l;
            descriptors.insert(descriptors.end(),
                               {c.x, c.y, c.z, M_PI * pack.harmonics[ch].l / 2.0, double(ch), double(a)});
        };

    TranslationGrid grid;
    const bool anchored = grid_plan().anchored;
    const bool translated = !std::getenv("RIRS_FOURIER_DIRECT")
                            && translation_sites(g, grid, anchored) && grid.cells >= layout.ranks;
    Row result;
    if (translated)
    {
        distributed::FourierModes modes(g, g.centers, grid, pack.waves.indices,
                                        layout.rank, layout.ranks, describe, origin);
        typedef void (*Mode)(cublasHandle_t, int, int, int, const double*, const double*, double*, double*,
                             double*, double*, size_t, bool);
        Mode project = reinterpret_cast<Mode>(dlsym(library, "fourier_mode"));
        if (!project) throw std::runtime_error(dlerror());
        const int channels = modes.channels;
        const size_t pairs = size_t(channels) * channels;
        const size_t pitch = checked_product(2 * modes.modes.size(), pairs);
        const int chunk = 2048;
        Buffer chi;
        Buffer quadrature;
        Buffer derivative;
        Buffer coefficients;
        Buffer orbitals;
        Buffer waves_dev;
        chi.reserve(size_t(2) * channels * chunk);
        quadrature.reserve(size_t(2) * channels * chunk);
        if (adjoint) derivative.reserve(size_t(2) * channels * chunk);
        orbitals.load(modes.orbitals);
        coefficients.reserve(checked_product(adjoint ? 3 : 1, pitch));
        Row packet;
        typedef void (*Strain)(cublasHandle_t, int, int, int, const double*, const double*, double*, double*,
                               double*, const double*, double*);
        Strain contract = nullptr;
        Buffer panel;
        Buffer stress;
        if (adjoint && strain)
        {
            contract = reinterpret_cast<Strain>(dlsym(library, "gamma_mode_strain"));
            if (!contract) throw std::runtime_error(dlerror());
            const Row zero(9);
            stress.load(zero);
            assemble_sparse_modes(g, grid, modes, h, coefficients, layout, nullptr, adjoint, true, panel);
        }
        for (size_t q = 0; q < modes.modes.size(); ++q)
        {
            const std::vector<size_t>& indices = modes.waves[q];
            if (indices.empty()) throw std::invalid_argument("unoccupied Fourier mode");
            double* mode = coefficients.data + 2 * q * pairs;
            if (contract)
            {
                const size_t bytes = 2 * pairs * sizeof(double);
                distributed::check(cudaMemcpy(panel.data, mode, bytes, cudaMemcpyDeviceToDevice),
                                   "sparse strain mode");
            }
            for (size_t first = 0; first < indices.size(); first += chunk)
            {
                const int count = std::min<size_t>(chunk, indices.size() - first);
                packet.resize(size_t(count) * stride);
                #pragma omp parallel for
                for (int i = 0; i < count; ++i)
                    pack(packet.data() + size_t(i) * stride, indices[first + i]);
                waves_dev.load(packet);
                project(h, channels, count, stride, waves_dev.data, orbitals.data, chi.data,
                        quadrature.data, derivative.data, mode, pitch, first == 0);
                if (contract)
                    contract(h, channels, count, stride, waves_dev.data, orbitals.data, chi.data,
                             quadrature.data, derivative.data, panel.data, stress.data);
            }
        }
        distributed::check(cudaDeviceSynchronize(), "sparse Fourier projection");
        result = assemble_sparse_modes(g, grid, modes, h, coefficients, layout, v_out, adjoint, false, panel);
        if (contract)
        {
            result.resize(size_t(nf) + 9);
            distributed::download(result.data() + nf, stress.data, 9);
        }
    }
    else
    {
        typedef void (*BlockFn)(cublasHandle_t, int, int, int, int, const double*, const double*,
                                const double*, double*, double*, double*, double*, double*, bool, int);
        BlockFn run = reinterpret_cast<BlockFn>(dlsym(library, "gamma_block"));
        if (!run) throw std::runtime_error(dlerror());
        const Points& dirs = pack.waves.vectors;
        const int chunk = 1024;
        Buffer rowmap;
        Buffer colmap;
        Buffer left;
        Buffer right;
        Buffer metric;
        Buffer waves_dev;
        Buffer back;
        Buffer gradient;
        if (adjoint)
        {
            result.assign(size_t(nf) + (strain ? 9 : 0), 0.0);
            gradient.load(result);
        }
        Row packet;
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const BlockInfo& info_g = layout.blocks[blk_g];
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            Row rdesc;
            for (int a : info_g.atoms)
                for (int l = 0; l < g.naux(a); ++l) describe(rdesc, g.centers[a], a, l);
            Row cdesc;
            int total_cols = 0;
            for (int blk_h : nbrs)
            {
                const BlockInfo& info_h = layout.blocks[blk_h];
                total_cols += info_h.ncols;
                for (int b : info_h.atoms)
                    for (int l = 0; l < g.naux(b); ++l) describe(cdesc, g.centers[b], b, l);
            }
            const int rows = info_g.ncols;
            rowmap.load(rdesc);
            colmap.load(cdesc);
            left.reserve(size_t(2) * chunk * rows);
            right.reserve(size_t(2) * chunk * total_cols);
            if (adjoint)
            {
                back.reserve(size_t(2) * chunk * rows);
                Row packed_adj(size_t(rows) * total_cols);
                size_t col_pos = 0;
                for (size_t k = 0; k < nbrs.size(); ++k)
                {
                    const Row& blk = (*adjoint)[lg][k];
                    std::copy(blk.begin(), blk.end(), packed_adj.data() + size_t(rows) * col_pos);
                    col_pos += layout.blocks[nbrs[k]].ncols;
                }
                metric.load(packed_adj);
            }
            else metric.reserve(size_t(rows) * total_cols);

            for (size_t first = 0; first < dirs.size(); first += chunk)
            {
                const int count = std::min<size_t>(chunk, dirs.size() - first);
                packet.resize(size_t(count) * stride);
                #pragma omp parallel for
                for (int k = 0; k < count; ++k)
                    pack(packet.data() + size_t(k) * stride, first + k);
                waves_dev.load(packet);
                const int stress_offset = strain ? nf : 0;
                run(h, rows, total_cols, count, stride, waves_dev.data, rowmap.data, colmap.data,
                    left.data, right.data, metric.data, adjoint ? back.data : nullptr,
                    adjoint ? gradient.data : nullptr, first == 0, stress_offset);
            }
            if (!adjoint)
            {
                Row packed_v(size_t(rows) * total_cols);
                distributed::download(packed_v.data(), metric.data, packed_v.size());
                size_t col_pos = 0;
                for (size_t k = 0; k < nbrs.size(); ++k)
                {
                    const int ncols = layout.blocks[nbrs[k]].ncols;
                    Row& dst = (*v_out)[lg][k];
                    std::copy_n(packed_v.data() + size_t(rows) * col_pos, size_t(rows) * ncols, dst.data());
                    col_pos += ncols;
                }
            }
        }
        if (adjoint) distributed::download(result.data(), gradient.data, result.size());
    }

    if (strain && adjoint && !table.split.omega)
    {
        Row monopoles(g.aux.back());
        Row packet(pack.stride());
        pack(packet.data(), 0);
        for (int a = 0; a < nat; ++a)
        {
            const double* first = packet.data() + 3 + pack.initial[g.type[a]];
            std::copy_n(first, g.naux(a), monopoles.data() + g.aux[a]);
        }
        double weight = 0.0;
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const BlockInfo& info_g = layout.blocks[blk_g];
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            const int ld = info_g.ncols;
            for (size_t k = 0; k < nbrs.size(); ++k)
            {
                const BlockInfo& info_h = layout.blocks[nbrs[k]];
                const Row& mat = (*adjoint)[lg][k];
                for (size_t ia = 0; ia < info_g.atoms.size(); ++ia)
                {
                    const int a = info_g.atoms[ia];
                    for (size_t ib = 0; ib < info_h.atoms.size(); ++ib)
                    {
                        const int b = info_h.atoms[ib];
                        for (int j = 0; j < g.naux(b); ++j)
                        {
                            const double mb = monopoles[g.aux[b] + j];
                            if (!mb) continue;
                            for (int i = 0; i < g.naux(a); ++i)
                                weight += mat[info_g.col_off[ia] + i + size_t(info_h.col_off[ib] + j) * ld]
                                          * monopoles[g.aux[a] + i] * mb;
                        }
                    }
                }
            }
        }
        for (int i = 0; i < 9; ++i)
            result[size_t(nf) + i] += weight * table.split.zero.strain[i] / table.split.zero.value;
    }

    std::printf("RIRS_LINEAR_FOURIER,%d,%d,%d,%.9g\n", layout.rank, int(adjoint != nullptr),
                int(translated), grid_seconds() - begin);
    return result;
}
} // namespace linear
} // namespace rirs
#endif
