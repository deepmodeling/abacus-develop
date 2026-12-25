#ifndef ABACUS_RIRS_LINEAR_SPARSE_X_H
#define ABACUS_RIRS_LINEAR_SPARSE_X_H

#include "gpu.h"
#include "linear_plan.h"
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace rirs
{
namespace linear
{
struct IntBuffer
{
    int* data = nullptr;
    size_t capacity = 0;
    IntBuffer() = default;
    IntBuffer(const IntBuffer&) = delete;
    IntBuffer& operator=(const IntBuffer&) = delete;
    ~IntBuffer() { cudaFree(data); }
    void reserve(size_t count)
    {
        if (capacity >= count) return;
        cudaFree(data);
        data = nullptr;
        capacity = 0;
        const size_t bytes = checked_product(count, sizeof(int));
        if (cudaMalloc(&data, bytes) != cudaSuccess) throw std::bad_alloc();
        capacity = count;
    }
    void load(const std::vector<int>& values)
    {
        if (values.empty()) return;
        reserve(values.size());
        if (cudaMemcpy(data, values.data(), values.size() * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess)
            throw std::runtime_error("RI-RS linear int upload failed");
    }
};

struct AtomX
{
    int nrows = 0;
    int ncols = 0;
    std::vector<int> nbr_atoms;
    std::vector<int> col_off;
    Row values;
};

struct SparseX
{
    std::vector<AtomX> atoms;

    template<class Basis>
    void build(const Geometry& g, const Points& points, double cutoff, const Basis& basis,
               const LinearLayout& layout, const std::vector<bool>& needed)
    {
        const int nat = layout.nat;
        const int alpha = layout.alpha;
        atoms.clear();
        atoms.resize(nat);
        const Points centers = LinearLayout::unit_centers(g);
        const ImageCells cells(g.centers, std::max(cutoff, 4.0));
        const double reach = 2.0 * cutoff + 1e-9;

        #pragma omp parallel for schedule(dynamic)
        for (int a = 0; a < nat; ++a)
        {
            if (!needed[a]) continue;
            AtomX& ax = atoms[a];
            ax.nrows = alpha * g.width(a);
            const int row0 = alpha * g.ao[a];
            double r_pt_max = 0.0;
            for (int r = 0; r < ax.nrows; ++r)
                r_pt_max = std::max(r_pt_max, (points[row0 + r] - centers[a]).norm());
            const std::vector<size_t> img_ids =
                cells.within(g.centers, centers[a], r_pt_max + cutoff + 1e-9);
            std::vector<size_t> active_imgs;
            active_imgs.reserve(img_ids.size());
            std::vector<int> active_atoms;
            active_atoms.reserve(img_ids.size());
            for (size_t img : img_ids)
            {
                const Point& center_b = g.centers[img];
                bool hit = false;
                for (int r = 0; r < ax.nrows; ++r)
                {
                    if ((points[row0 + r] - center_b).norm() < cutoff)
                    {
                        hit = true;
                        break;
                    }
                }
                if (hit)
                {
                    active_imgs.push_back(img);
                    active_atoms.push_back(g.images[img].first);
                }
            }
            std::sort(active_atoms.begin(), active_atoms.end());
            active_atoms.erase(std::unique(active_atoms.begin(), active_atoms.end()), active_atoms.end());
            ax.nbr_atoms.swap(active_atoms);
            ax.col_off.resize(ax.nbr_atoms.size() + 1, 0);
            for (size_t k = 0; k < ax.nbr_atoms.size(); ++k)
                ax.col_off[k + 1] = ax.col_off[k] + g.width(ax.nbr_atoms[k]);
            ax.ncols = ax.col_off.back();
            ax.values.assign(size_t(ax.nrows) * ax.ncols, 0.0);

            for (size_t img : active_imgs)
            {
                const int b = g.images[img].first;
                const std::vector<int>::const_iterator it =
                    std::lower_bound(ax.nbr_atoms.begin(), ax.nbr_atoms.end(), b);
                const int col0 = ax.col_off[static_cast<size_t>(it - ax.nbr_atoms.begin())];
                const Point& center_b = g.centers[img];
                for (int r = 0; r < ax.nrows; ++r)
                {
                    const Point delta = points[row0 + r] - center_b;
                    if (delta.norm() < cutoff)
                        evaluate(basis[g.type[b]], delta,
                                 ax.values.data() + r + size_t(col0) * ax.nrows, ax.nrows);
                }
            }
        }
    }
};

inline void pack_d_submatrix(const Row& d, int m, const std::vector<int>& ao,
                             const std::vector<int>& row_atoms, const std::vector<int>& row_off,
                             const std::vector<int>& col_atoms, const std::vector<int>& col_off,
                             int m_row, int m_col, Row& out)
{
    out.resize(size_t(m_row) * m_col);
    #pragma omp parallel for schedule(static)
    for (size_t jc = 0; jc < col_atoms.size(); ++jc)
    {
        const int b = col_atoms[jc];
        const int wb = ao[b + 1] - ao[b];
        const int c0 = col_off[jc];
        for (int j = 0; j < wb; ++j)
        {
            const double* dcol = d.data() + size_t(ao[b] + j) * m;
            double* dst = out.data() + size_t(c0 + j) * m_row;
            for (size_t ir = 0; ir < row_atoms.size(); ++ir)
            {
                const int a = row_atoms[ir];
                const int wa = ao[a + 1] - ao[a];
                std::copy_n(dcol + ao[a], wa, dst + row_off[ir]);
            }
        }
    }
}

inline void build_xd_act(cublasHandle_t handle, const SparseX& sx, const std::vector<int>& act_atoms,
                         const std::vector<int>& act_row_off, int n_act,
                         const std::vector<int>& u_map, int m_u, int m_act,
                         const double* d_u_dev, Buffer& x_chunk_dev, double* xd_act_dev)
{
    const double one = 1.0;
    const double zero = 0.0;
    const int chunk_cap = 2048;
    Row x_chunk;
    for (size_t a_begin = 0; a_begin < act_atoms.size();)
    {
        size_t a_end = a_begin;
        int rows = 0;
        while (a_end < act_atoms.size())
        {
            const int na = sx.atoms[act_atoms[a_end]].nrows;
            if (rows > 0 && rows + na > chunk_cap) break;
            rows += na;
            ++a_end;
        }
        x_chunk.assign(size_t(rows) * m_u, 0.0);
        const int base_row = act_row_off[a_begin];
        #pragma omp parallel for schedule(dynamic)
        for (size_t idx = a_begin; idx < a_end; ++idx)
        {
            const AtomX& ax = sx.atoms[act_atoms[idx]];
            const int r0 = act_row_off[idx] - base_row;
            for (size_t k = 0; k < ax.nbr_atoms.size(); ++k)
            {
                const int u_col0 = u_map[ax.nbr_atoms[k]];
                const int w = ax.col_off[k + 1] - ax.col_off[k];
                for (int j = 0; j < w; ++j)
                {
                    const double* src = ax.values.data() + size_t(ax.col_off[k] + j) * ax.nrows;
                    double* dst = x_chunk.data() + r0 + size_t(u_col0 + j) * rows;
                    std::copy_n(src, ax.nrows, dst);
                }
            }
        }
        x_chunk_dev.load(x_chunk);
        if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, m_act, m_u, &one,
                        x_chunk_dev.data, rows, d_u_dev, m_u, &zero,
                        xd_act_dev + base_row, n_act) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear xd_act GEMM");
        a_begin = a_end;
    }
}

inline void contract_back_to_h(cublasHandle_t handle, const SparseX& sx,
                               const std::vector<int>& act_atoms, const std::vector<int>& act_row_off,
                               int n_act, const std::vector<int>& u_atoms, const std::vector<int>& u_off,
                               const std::vector<int>& u_map, int m_u,
                               const std::vector<int>& ao_atoms, const std::vector<int>& ao_off,
                               int m_act, const std::vector<int>& ao, int m,
                               const double* back_dev, Buffer& x_chunk_dev, Buffer& h_sub_dev, Row& h_out)
{
    const double two = 2.0;
    const double one = 1.0;
    const double zero = 0.0;
    h_sub_dev.reserve(size_t(m_u) * m_act);
    const int chunk_cap = 2048;
    Row x_chunk;
    bool first = true;
    for (size_t a_begin = 0; a_begin < act_atoms.size();)
    {
        size_t a_end = a_begin;
        int rows = 0;
        while (a_end < act_atoms.size())
        {
            const int na = sx.atoms[act_atoms[a_end]].nrows;
            if (rows > 0 && rows + na > chunk_cap) break;
            rows += na;
            ++a_end;
        }
        x_chunk.assign(size_t(rows) * m_u, 0.0);
        const int base_row = act_row_off[a_begin];
        #pragma omp parallel for schedule(dynamic)
        for (size_t idx = a_begin; idx < a_end; ++idx)
        {
            const AtomX& ax = sx.atoms[act_atoms[idx]];
            const int r0 = act_row_off[idx] - base_row;
            for (size_t k = 0; k < ax.nbr_atoms.size(); ++k)
            {
                const int u_col0 = u_map[ax.nbr_atoms[k]];
                const int w = ax.col_off[k + 1] - ax.col_off[k];
                for (int j = 0; j < w; ++j)
                {
                    const double* src = ax.values.data() + size_t(ax.col_off[k] + j) * ax.nrows;
                    double* dst = x_chunk.data() + r0 + size_t(u_col0 + j) * rows;
                    std::copy_n(src, ax.nrows, dst);
                }
            }
        }
        x_chunk_dev.load(x_chunk);
        const double beta = first ? zero : one;
        if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, m_u, m_act, rows, &two,
                        x_chunk_dev.data, rows, back_dev + base_row, n_act, &beta,
                        h_sub_dev.data, m_u) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear back-to-H GEMM");
        first = false;
        a_begin = a_end;
    }
    if (first) return;
    Row h_sub(size_t(m_u) * m_act);
    if (cudaMemcpy(h_sub.data(), h_sub_dev.data, h_sub.size() * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("RI-RS linear H submatrix download");
    #pragma omp parallel for schedule(static)
    for (size_t jc = 0; jc < ao_atoms.size(); ++jc)
    {
        const int b = ao_atoms[jc];
        const int wb = ao[b + 1] - ao[b];
        const int c0 = ao_off[jc];
        for (int j = 0; j < wb; ++j)
        {
            const double* src = h_sub.data() + size_t(c0 + j) * m_u;
            double* dst = h_out.data() + size_t(ao[b] + j) * m;
            for (size_t ir = 0; ir < u_atoms.size(); ++ir)
            {
                const int a = u_atoms[ir];
                const int wa = ao[a + 1] - ao[a];
                const int r0 = u_off[ir];
                for (int i = 0; i < wa; ++i) dst[ao[a] + i] += src[r0 + i];
            }
        }
    }
}
} // namespace linear
} // namespace rirs
#endif
