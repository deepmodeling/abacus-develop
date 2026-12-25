#ifndef ABACUS_RIRS_LINEAR_ADJOINT_H
#define ABACUS_RIRS_LINEAR_ADJOINT_H

#include "linear_fourier.h"
#include "linear_quad.h"
#include <dlfcn.h>

namespace rirs
{
namespace linear
{
typedef void (*LinearGramOpFn)(int, int, bool, double, const double*, double*);

inline void pack_block_x(const SparseX& sx, const BlockInfo& info, const std::vector<int>& u_map,
                         int m_u, Row& out)
{
    out.assign(size_t(info.nrows) * m_u, 0.0);
    for (size_t ia = 0; ia < info.atoms.size(); ++ia)
    {
        const AtomX& ax = sx.atoms[info.atoms[ia]];
        const int r0 = info.row_off[ia];
        for (size_t k = 0; k < ax.nbr_atoms.size(); ++k)
        {
            const int u_col0 = u_map[ax.nbr_atoms[k]];
            const int w = ax.col_off[k + 1] - ax.col_off[k];
            for (int j = 0; j < w; ++j)
            {
                const double* src = ax.values.data() + size_t(ax.col_off[k] + j) * ax.nrows;
                double* dst = out.data() + r0 + size_t(u_col0 + j) * info.nrows;
                std::copy_n(src, ax.nrows, dst);
            }
        }
    }
}

inline void collect_block_ao_union(const LinearLayout& layout, const SparseX& sx,
                                   const std::vector<int>& blk_list, const std::vector<int>& ao,
                                   std::vector<int>& u_atoms, std::vector<int>& u_off,
                                   std::vector<int>& u_map, int& m_u)
{
    u_atoms.clear();
    for (int blk : blk_list)
    {
        for (int a : layout.blocks[blk].atoms)
            u_atoms.insert(u_atoms.end(), sx.atoms[a].nbr_atoms.begin(), sx.atoms[a].nbr_atoms.end());
    }
    std::sort(u_atoms.begin(), u_atoms.end());
    u_atoms.erase(std::unique(u_atoms.begin(), u_atoms.end()), u_atoms.end());
    u_off.assign(u_atoms.size() + 1, 0);
    u_map.assign(layout.nat, -1);
    for (size_t k = 0; k < u_atoms.size(); ++k)
    {
        u_map[u_atoms[k]] = u_off[k];
        u_off[k + 1] = u_off[k] + (ao[u_atoms[k] + 1] - ao[u_atoms[k]]);
    }
    m_u = u_off.back();
}

template<class Basis>
void compute_sparse_adjoints(QuadratureLibrary& work, const Geometry& g, const Basis& basis,
                             const Points& sample_points, double ao_cutoff,
                             const LinearLayout& layout, const LinearConfig& cfg,
                             const SparseX& sx, const Row& d, const Row& c_global,
                             const SparseBlocks& v_blocks, const Buffer* v_pool,
                             const std::vector<std::vector<size_t>>& v_off,
                             const SparseBlocks& g_blocks, const Buffer* g_pool,
                             const std::vector<std::vector<size_t>>& g_off, Row* h_out,
                             SparseBlocks* m_blocks, Row* forces)
{
    if (!h_out && !m_blocks && !forces) return;
    cublasHandle_t blas = work.handle;
    LinearGramOpFn sq_fn = reinterpret_cast<LinearGramOpFn>(dlsym(work.lib.get(), "linear_square_gram"));
    LinearGramOpFn adj_fn = reinterpret_cast<LinearGramOpFn>(dlsym(work.lib.get(), "linear_gram_adjoint"));
    if (!sq_fn || !adj_fn) throw std::runtime_error("Missing linear gram kernels in RIRS_LIB");

    const int nlocal = static_cast<int>(layout.local_blocks.size());
    if (m_blocks)
    {
        m_blocks->resize(nlocal);
        for (int lg = 0; lg < nlocal; ++lg)
            (*m_blocks)[lg].resize(layout.q_nbrs[layout.local_blocks[lg]].size());
    }

    Row ao_tables;
    std::vector<size_t> ao_tab_off;
    std::vector<int> ao_tab_cnt;
    Buffer ao_dt;
    Buffer force_dev;
    Buffer pt_xyz_dev;
    Buffer pt_img_dev;
    IntBuffer ao_map_dev;
    LinearPointRespFn pt_fn = nullptr;
    Points unit_centers;
    std::unique_ptr<ImageCells> ao_cells;
    if (forces)
    {
        pt_fn = reinterpret_cast<LinearPointRespFn>(dlsym(work.lib.get(), "linear_point_response"));
        if (!pt_fn) throw std::runtime_error("Missing linear_point_response in RIRS_LIB");
        const Basis* no_aux = nullptr;
        const GridPlan& plan = grid_plan();
        orbital_tables(basis, no_aux, g, plan, ao_tables, ao_tab_off, ao_tab_cnt);
        ao_dt.load(ao_tables);
        unit_centers = LinearLayout::unit_centers(g);
        ao_cells.reset(new ImageCells(g.centers, std::max(ao_cutoff, 4.0)));
        Row zero_f(forces->size(), 0.0);
        force_dev.load(zero_f);
    }

    Buffer cg_dev;
    Buffer ch_dev;
    Buffer v_dev;
    Buffer g_dev;
    Buffer q_dev;
    Buffer w_dev;
    Buffer tmp_dev;
    Buffer ug_dev;
    Buffer xg_dev;
    Buffer xh_dev;
    Buffer d_sub_dev;
    Buffer h_sub_dev;
    const double one = 1.0;
    const double zero = 0.0;
    const double minus_one = -1.0;

    for (int lg = 0; lg < nlocal; ++lg)
    {
        const int blk_g = layout.local_blocks[lg];
        const BlockInfo& info_g = layout.blocks[blk_g];
        const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
        std::vector<int> ug_atoms;
        std::vector<int> ug_off;
        std::vector<int> ug_map;
        int m_ug = 0;
        collect_block_ao_union(layout, sx, {blk_g}, g.ao, ug_atoms, ug_off, ug_map, m_ug);
        std::vector<int> uh_atoms;
        std::vector<int> uh_off;
        std::vector<int> uh_map;
        int m_uh = 0;
        collect_block_ao_union(layout, sx, nbrs, g.ao, uh_atoms, uh_off, uh_map, m_uh);

        const int ng = info_g.nrows;
        const int pg = info_g.ncols;
        cg_dev.reserve(size_t(ng) * pg);
        distributed::upload(cg_dev.data, c_global.data() + layout.c_offsets[blk_g], size_t(ng) * pg);
        ug_dev.reserve(size_t(ng) * m_uh);
        if (cudaMemset(ug_dev.data, 0, size_t(ng) * m_uh * sizeof(double)) != cudaSuccess)
            throw std::runtime_error("RI-RS linear clear ug_dev");

        Row xh_host;
        for (size_t k = 0; k < nbrs.size(); ++k)
        {
            const int blk_h = nbrs[k];
            const BlockInfo& info_h = layout.blocks[blk_h];
            const int nh = info_h.nrows;
            const int ph = info_h.ncols;
            ch_dev.reserve(size_t(nh) * ph);
            distributed::upload(ch_dev.data, c_global.data() + layout.c_offsets[blk_h], size_t(nh) * ph);
            const double* v_ptr = nullptr;
            if (v_pool && v_pool->data) v_ptr = v_pool->data + v_off[lg][k];
            else
            {
                v_dev.load(v_blocks[lg][k]);
                v_ptr = v_dev.data;
            }
            tmp_dev.reserve(size_t(ng) * ph);
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, ph, pg, &one,
                            cg_dev.data, ng, v_ptr, pg, &zero, tmp_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj CV GEMM");
            w_dev.reserve(size_t(ng) * nh);
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, ng, nh, ph, &one,
                            tmp_dev.data, ng, ch_dev.data, nh, &zero, w_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj CVCt GEMM");
            const double* g_ptr = nullptr;
            if (g_pool && g_pool->data) g_ptr = g_pool->data + g_off[lg][k];
            else
            {
                g_dev.load(g_blocks[lg][k]);
                g_ptr = g_dev.data;
            }
            adj_fn(ng, nh, blk_h == blk_g, cfg.ridge, g_ptr, w_dev.data);
            pack_block_x(sx, info_h, uh_map, m_uh, xh_host);
            xh_dev.load(xh_host);
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, m_uh, nh, &one,
                            w_dev.data, ng, xh_dev.data, nh, &one, ug_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj WX GEMM");
            if (m_blocks)
            {
                q_dev.reserve(size_t(ng) * nh);
                sq_fn(ng, nh, blk_h == blk_g, cfg.ridge, g_ptr, q_dev.data);
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, ph, nh, &one,
                                q_dev.data, ng, ch_dev.data, nh, &zero, tmp_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear adj QC GEMM");
                v_dev.reserve(size_t(pg) * ph);
                if (cublasDgemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, pg, ph, ng, &minus_one,
                                cg_dev.data, ng, tmp_dev.data, ng, &zero, v_dev.data, pg) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear adj CtQC GEMM");
                (*m_blocks)[lg][k].resize(size_t(pg) * ph);
                distributed::download((*m_blocks)[lg][k].data(), v_dev.data, size_t(pg) * ph);
            }
        }

        if (h_out)
        {
            Row xg_host;
            pack_block_x(sx, info_g, ug_map, m_ug, xg_host);
            xg_dev.load(xg_host);
            h_sub_dev.reserve(size_t(m_ug) * m_uh);
            if (cublasDgemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, m_ug, m_uh, ng, &one,
                            xg_dev.data, ng, ug_dev.data, ng, &zero, h_sub_dev.data, m_ug) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj XtU GEMM");
            Row h_sub(size_t(m_ug) * m_uh);
            distributed::download(h_sub.data(), h_sub_dev.data, h_sub.size());
            #pragma omp parallel for schedule(static)
            for (size_t jc = 0; jc < uh_atoms.size(); ++jc)
            {
                const int b = uh_atoms[jc];
                const int wb = g.width(b);
                const int c0 = uh_off[jc];
                for (int j = 0; j < wb; ++j)
                {
                    const double* src = h_sub.data() + size_t(c0 + j) * m_ug;
                    double* dst = h_out->data() + size_t(g.ao[b] + j) * layout.m;
                    for (size_t ir = 0; ir < ug_atoms.size(); ++ir)
                    {
                        const int a = ug_atoms[ir];
                        const int wa = g.width(a);
                        const int r0 = ug_off[ir];
                        for (int i = 0; i < wa; ++i) dst[g.ao[a] + i] += src[r0 + i];
                    }
                }
            }
        }
        if (forces)
        {
            Row d_sub;
            pack_d_submatrix(d, layout.m, g.ao, uh_atoms, uh_off, ug_atoms, ug_off, m_uh, m_ug, d_sub);
            d_sub_dev.load(d_sub);
            h_sub_dev.reserve(size_t(ng) * m_ug);
            const double four = 4.0;
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, m_ug, m_uh, &four,
                            ug_dev.data, ng, d_sub_dev.data, m_uh, &zero, h_sub_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj 4uD GEMM");
            std::vector<int> ug_ao_map(layout.m, -1);
            for (size_t k = 0; k < ug_atoms.size(); ++k)
            {
                const int b = ug_atoms[k];
                for (int l = 0; l < g.width(b); ++l) ug_ao_map[g.ao[b] + l] = ug_off[k] + l;
            }
            ao_map_dev.load(ug_ao_map);
            std::vector<size_t> blk_imgs;
            Row xyz;
            xyz.reserve(size_t(7) * ng);
            for (int a : info_g.atoms)
            {
                const std::vector<size_t> near_imgs =
                    ao_cells->within(g.centers, unit_centers[a], 2.0 * ao_cutoff + 1e-9);
                blk_imgs.insert(blk_imgs.end(), near_imgs.begin(), near_imgs.end());
                const int r0 = layout.alpha * g.ao[a];
                const int na = layout.alpha * g.width(a);
                const Point& ca = unit_centers[a];
                for (int r = 0; r < na; ++r)
                {
                    const Point& q = sample_points[r0 + r];
                    xyz.insert(xyz.end(), {q.x, q.y, q.z, double(a), ca.x, ca.y, ca.z});
                }
            }
            std::sort(blk_imgs.begin(), blk_imgs.end());
            blk_imgs.erase(std::unique(blk_imgs.begin(), blk_imgs.end()), blk_imgs.end());
            Row pt_imgs;
            for (size_t j : blk_imgs)
            {
                const int b = g.images[j].first;
                if (ug_map[b] < 0) continue;
                const int t = g.type[b];
                const Point& r = g.centers[j];
                const double lmax = double(basis[t].size() - 1);
                const double reach = std::min(ao_cutoff, g.ao_radius[t]);
                pt_imgs.insert(pt_imgs.end(), {r.x, r.y, r.z, double(ao_tab_off[b]), double(ao_tab_cnt[b]),
                                               lmax, reach, double(b)});
            }
            const int pt_img_cnt = static_cast<int>(pt_imgs.size() / 8);
            const int strain_off = forces->size() > size_t(3) * layout.nat ? 3 * layout.nat : 0;
            pt_img_dev.load(pt_imgs);
            pt_xyz_dev.load(xyz);
            pt_fn(ng, pt_img_cnt, strain_off, pt_xyz_dev.data, pt_img_dev.data, ao_dt.data,
                  ao_map_dev.data, h_sub_dev.data, force_dev.data);
        }
    }

    if (forces)
    {
        Row pt_partial(forces->size(), 0.0);
        distributed::download(pt_partial.data(), force_dev.data, pt_partial.size());
        for (size_t i = 0; i < forces->size(); ++i) (*forces)[i] += pt_partial[i];
    }
}
} // namespace linear
} // namespace rirs
#endif
