#ifndef ABACUS_RIRS_LINEAR_SOLVER_H
#define ABACUS_RIRS_LINEAR_SOLVER_H

#include "linear_adjoint.h"
#include "local_solver.h"
#include "matrix_collective.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <cstdio>
#include <dlfcn.h>

namespace rirs
{
namespace linear
{
struct BlockPCGSolver
{
    SparseBlocks v_blocks;
    Buffer v_pool_persistent;
    std::vector<std::vector<size_t>> v_off_persistent;
    bool v_on_gpu = false;
    std::vector<Row> lv_host;

    void factor_v_diagonals(const LinearLayout& layout)
    {
        const int nlocal = static_cast<int>(layout.local_blocks.size());
        lv_host.resize(nlocal);
        v_off_persistent.assign(nlocal, std::vector<size_t>());
        size_t v_total = 0;
        LocalSolver solver;
        Buffer work;
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            const size_t diag_k = static_cast<size_t>(
                std::lower_bound(nbrs.begin(), nbrs.end(), blk_g) - nbrs.begin());
            const int p_g = layout.blocks[blk_g].ncols;
            work.load(v_blocks[lg][diag_k]);
            solver.factor(CUBLAS_FILL_MODE_LOWER, p_g, work.data, "RI-RS linear V diagonal Cholesky");
            lv_host[lg].resize(size_t(p_g) * p_g);
            distributed::download(lv_host[lg].data(), work.data, lv_host[lg].size());
            v_off_persistent[lg].resize(v_blocks[lg].size());
            for (size_t k = 0; k < v_blocks[lg].size(); ++k)
            {
                v_off_persistent[lg][k] = v_total;
                v_total += v_blocks[lg][k].size();
            }
        }
        work.clear();
        size_t free_mem = 0;
        size_t total_mem = 0;
        cudaMemGetInfo(&free_mem, &total_mem);
        const size_t v_bytes = v_total * sizeof(double);
        if (v_total > 0 && v_bytes * 3 < free_mem)
        {
            v_pool_persistent.reserve(v_total);
            for (int lg = 0; lg < nlocal; ++lg)
            {
                for (size_t k = 0; k < v_blocks[lg].size(); ++k)
                {
                    distributed::upload(v_pool_persistent.data + v_off_persistent[lg][k],
                                        v_blocks[lg][k].data(), v_blocks[lg][k].size());
                }
            }
            v_on_gpu = true;
            SparseBlocks().swap(v_blocks);
        }
    }

    static void apply_preconditioner(cublasHandle_t blas, LocalSolver& solver,
                                     const LinearLayout& layout,
                                     const double* lq_pool, const std::vector<size_t>& lq_off,
                                     const double* lv_pool, const std::vector<size_t>& lv_off,
                                     const Row& r_local, Row& z_local,
                                     Buffer& buf_a, Buffer& buf_b)
    {
        const double one = 1.0;
        const double zero = 0.0;
        const int nlocal = static_cast<int>(layout.local_blocks.size());
        size_t pos = 0;
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const int ng = layout.blocks[blk_g].nrows;
            const int pg = layout.blocks[blk_g].ncols;
            const size_t area = size_t(ng) * pg;
            buf_a.reserve(area);
            buf_b.reserve(area);
            distributed::upload(buf_a.data, r_local.data() + pos, area);
            double* lq_ptr = const_cast<double*>(lq_pool + lq_off[lg]);
            double* lv_ptr = const_cast<double*>(lv_pool + lv_off[lg]);
            solver.solve(CUBLAS_FILL_MODE_LOWER, ng, pg, lq_ptr, buf_a.data);
            if (cublasDgeam(blas, CUBLAS_OP_T, CUBLAS_OP_N, pg, ng, &one, buf_a.data, ng,
                            &zero, buf_b.data, pg, buf_b.data, pg) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear precond transpose 1");
            solver.solve(CUBLAS_FILL_MODE_LOWER, pg, ng, lv_ptr, buf_b.data);
            if (cublasDgeam(blas, CUBLAS_OP_T, CUBLAS_OP_N, ng, pg, &one, buf_b.data, pg,
                            &zero, buf_a.data, ng, buf_a.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear precond transpose 2");
            distributed::download(z_local.data() + pos, buf_a.data, area);
            pos += area;
        }
    }

    static void pack_local_to_global(const LinearLayout& layout, const Row& local_vec,
                                     Row& global_vec, MPI_Comm comm)
    {
        global_vec.assign(layout.c_total, 0.0);
        size_t pos = 0;
        for (int blk_g : layout.local_blocks)
        {
            const size_t area = layout.c_offsets[blk_g + 1] - layout.c_offsets[blk_g];
            std::copy_n(local_vec.data() + pos, area, global_vec.data() + layout.c_offsets[blk_g]);
            pos += area;
        }
        sum_matrix(global_vec.data(), global_vec.size(), comm);
    }

    static double local_dot(const Row& a, const Row& b)
    {
        double sum = 0.0;
        #pragma omp parallel for reduction(+:sum)
        for (size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
        Parallel_Reduce::reduce_all(sum);
        return sum;
    }

    template<class Basis>
    double solve_and_differentiate(const Geometry& g, const Basis& basis, const Points& sample_points,
                                   double ao_cutoff, const LinearLayout& layout, const LinearConfig& cfg,
                                   const SparseX& sx, const Row& d, const Row& y_global,
                                   Row& c_global, bool warm_start, double target_tol,
                                   MPI_Comm comm, Row* h_out, SparseBlocks* m_blocks, Row* forces)
    {
        const double tic = grid_seconds();
        const int nlocal = static_cast<int>(layout.local_blocks.size());
        QuadratureLibrary work;
        work.open(std::getenv("RIRS_LIB"));
        cublasHandle_t blas = work.handle;
        LocalSolver solver;
        LinearGramOpFn sq_fn = reinterpret_cast<LinearGramOpFn>(dlsym(work.lib.get(), "linear_square_gram"));
        if (!sq_fn) throw std::runtime_error("Missing linear_square_gram in RIRS_LIB");

        // 1. Pre-size G, Q, V, Lq, Lv pools and check GPU residency budget (saves host RAM & PCIe).
        std::vector<std::vector<size_t>> g_off(nlocal);
        std::vector<std::vector<size_t>> v_off(nlocal);
        std::vector<size_t> lq_off(nlocal, 0);
        std::vector<size_t> lv_off(nlocal, 0);
        size_t g_total_elems = 0;
        size_t v_total_elems = 0;
        size_t lq_total_elems = 0;
        size_t lv_total_elems = 0;
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const int ng = layout.blocks[blk_g].nrows;
            const int pg = layout.blocks[blk_g].ncols;
            lq_off[lg] = lq_total_elems;
            lv_off[lg] = lv_total_elems;
            lq_total_elems += size_t(ng) * ng;
            lv_total_elems += size_t(pg) * pg;
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            g_off[lg].resize(nbrs.size());
            v_off[lg].resize(nbrs.size());
            for (size_t k = 0; k < nbrs.size(); ++k)
            {
                const int nh = layout.blocks[nbrs[k]].nrows;
                const int ph = layout.blocks[nbrs[k]].ncols;
                g_off[lg][k] = g_total_elems;
                v_off[lg][k] = v_on_gpu ? v_off_persistent[lg][k] : v_total_elems;
                g_total_elems += size_t(ng) * nh;
                v_total_elems += size_t(pg) * ph;
            }
        }

        size_t free_mem = 0;
        size_t total_mem = 0;
        cudaMemGetInfo(&free_mem, &total_mem);
        const size_t extra_v = v_on_gpu ? 0 : v_total_elems;
        const size_t pool_bytes =
            (2 * g_total_elems + extra_v + lq_total_elems + lv_total_elems + layout.c_total) * sizeof(double);
        const size_t reserve_margin = size_t(1536) << 20;
        const bool resident = (free_mem > reserve_margin && pool_bytes < free_mem - reserve_margin);

        Buffer g_pool;
        Buffer q_pool;
        Buffer v_pool_temp;
        Buffer lq_pool;
        Buffer lv_pool;
        SparseBlocks g_blocks_host;
        lq_pool.reserve(lq_total_elems);
        lv_pool.reserve(lv_total_elems);
        for (int lg = 0; lg < nlocal; ++lg)
            distributed::upload(lv_pool.data + lv_off[lg], lv_host[lg].data(), lv_host[lg].size());

        const Buffer* active_v_pool = v_on_gpu ? &v_pool_persistent : nullptr;
        if (resident)
        {
            g_pool.reserve(g_total_elems);
            q_pool.reserve(g_total_elems);
            if (!v_on_gpu)
            {
                v_pool_temp.reserve(v_total_elems);
                for (int lg = 0; lg < nlocal; ++lg)
                {
                    for (size_t k = 0; k < v_blocks[lg].size(); ++k)
                        distributed::upload(v_pool_temp.data + v_off[lg][k], v_blocks[lg][k].data(),
                                            v_blocks[lg][k].size());
                }
                active_v_pool = &v_pool_temp;
            }
        }
        else g_blocks_host.resize(nlocal);

        // 2. Build sparse G and Q directly into GPU pools (0 host RAM when resident!) + factor Lq.
        Buffer d_sub_dev;
        Buffer xg_dev;
        Buffer xh_dev;
        Buffer xd_g_dev;
        Buffer g_tmp;
        Buffer q_tmp;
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

            Row d_sub;
            pack_d_submatrix(d, layout.m, g.ao, ug_atoms, ug_off, uh_atoms, uh_off, m_ug, m_uh, d_sub);
            d_sub_dev.load(d_sub);
            Row xg_host;
            pack_block_x(sx, info_g, ug_map, m_ug, xg_host);
            xg_dev.load(xg_host);
            xd_g_dev.reserve(size_t(info_g.nrows) * m_uh);
            const double one = 1.0;
            const double zero = 0.0;
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, info_g.nrows, m_uh, m_ug, &one,
                            xg_dev.data, info_g.nrows, d_sub_dev.data, m_ug, &zero,
                            xd_g_dev.data, info_g.nrows) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear XD_g GEMM");

            if (!resident) g_blocks_host[lg].resize(nbrs.size());
            Row xh_host;
            for (size_t k = 0; k < nbrs.size(); ++k)
            {
                const int blk_h = nbrs[k];
                const BlockInfo& info_h = layout.blocks[blk_h];
                pack_block_x(sx, info_h, uh_map, m_uh, xh_host);
                xh_dev.load(xh_host);
                const size_t area = size_t(info_g.nrows) * info_h.nrows;
                double* g_ptr = nullptr;
                double* q_ptr = nullptr;
                if (resident)
                {
                    g_ptr = g_pool.data + g_off[lg][k];
                    q_ptr = q_pool.data + g_off[lg][k];
                }
                else
                {
                    g_tmp.reserve(area);
                    q_tmp.reserve(area);
                    g_ptr = g_tmp.data;
                    q_ptr = q_tmp.data;
                }
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, info_g.nrows, info_h.nrows, m_uh, &one,
                                xd_g_dev.data, info_g.nrows, xh_dev.data, info_h.nrows, &zero,
                                g_ptr, info_g.nrows) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear G_gh GEMM");
                const bool is_diag = (blk_h == blk_g);
                sq_fn(info_g.nrows, info_h.nrows, is_diag, cfg.ridge, g_ptr, q_ptr);
                if (!resident)
                {
                    g_blocks_host[lg][k].resize(area);
                    distributed::download(g_blocks_host[lg][k].data(), g_ptr, area);
                }
                if (is_diag)
                {
                    double* lq_dst = lq_pool.data + lq_off[lg];
                    if (cudaMemcpy(lq_dst, q_ptr, area * sizeof(double), cudaMemcpyDeviceToDevice) != cudaSuccess)
                        throw std::runtime_error("RI-RS linear Lq copy");
                    solver.factor(CUBLAS_FILL_MODE_LOWER, info_g.nrows, lq_dst,
                                  "RI-RS linear Q diagonal Cholesky");
                }
            }
        }
        d_sub_dev.clear();
        xg_dev.clear();
        xh_dev.clear();
        xd_g_dev.clear();

        // 3. Extract locally-owned slices of Y and C, run GPU-resident B_AS PCG.
        size_t local_c_elems = 0;
        for (int blk_g : layout.local_blocks)
            local_c_elems += layout.c_offsets[blk_g + 1] - layout.c_offsets[blk_g];
        Row y_loc(local_c_elems, 0.0);
        Row c_loc(local_c_elems, 0.0);
        size_t loc_pos = 0;
        for (int blk_g : layout.local_blocks)
        {
            const size_t off = layout.c_offsets[blk_g];
            const size_t area = layout.c_offsets[blk_g + 1] - off;
            std::copy_n(y_global.data() + off, area, y_loc.data() + loc_pos);
            if (warm_start && c_global.size() == layout.c_total)
                std::copy_n(c_global.data() + off, area, c_loc.data() + loc_pos);
            loc_pos += area;
        }
        const double y_norm = std::sqrt(local_dot(y_loc, y_loc));
        Buffer p_global_dev;
        Buffer ap_dev;
        Buffer tmp_dev;
        Buffer v_tmp;

        const std::function<void(const Row&, Row&)> apply_action = [&](const Row& vec_global, Row& out_local) {
            const double one = 1.0;
            const double zero = 0.0;
            p_global_dev.load(vec_global);
            size_t pos = 0;
            for (int lg = 0; lg < nlocal; ++lg)
            {
                const int blk_g = layout.local_blocks[lg];
                const int ng = layout.blocks[blk_g].nrows;
                const int pg = layout.blocks[blk_g].ncols;
                const size_t area_g = size_t(ng) * pg;
                ap_dev.reserve(area_g);
                if (cudaMemset(ap_dev.data, 0, area_g * sizeof(double)) != cudaSuccess)
                    throw std::runtime_error("RI-RS linear clear ap_dev");
                const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
                for (size_t k = 0; k < nbrs.size(); ++k)
                {
                    const int blk_h = nbrs[k];
                    const int nh = layout.blocks[blk_h].nrows;
                    const int ph = layout.blocks[blk_h].ncols;
                    const double* p_ptr = p_global_dev.data + layout.c_offsets[blk_h];
                    const double* q_ptr = nullptr;
                    const double* v_ptr = nullptr;
                    if (resident) q_ptr = q_pool.data + g_off[lg][k];
                    else
                    {
                        g_tmp.load(g_blocks_host[lg][k]);
                        q_tmp.reserve(size_t(ng) * nh);
                        sq_fn(ng, nh, blk_h == blk_g, cfg.ridge, g_tmp.data, q_tmp.data);
                        q_ptr = q_tmp.data;
                    }
                    if (active_v_pool && active_v_pool->data) v_ptr = active_v_pool->data + v_off[lg][k];
                    else
                    {
                        v_tmp.load(v_blocks[lg][k]);
                        v_ptr = v_tmp.data;
                    }
                    tmp_dev.reserve(size_t(nh) * pg);
                    if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, nh, pg, ph, &one,
                                    p_ptr, nh, v_ptr, pg, &zero, tmp_dev.data, nh) != CUBLAS_STATUS_SUCCESS)
                        throw std::runtime_error("RI-RS linear action PV GEMM");
                    if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, pg, nh, &one,
                                    q_ptr, ng, tmp_dev.data, nh, &one, ap_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                        throw std::runtime_error("RI-RS linear action QPV GEMM");
                }
                distributed::download(out_local.data() + pos, ap_dev.data, area_g);
                pos += area_g;
            }
        };

        Row r_loc = y_loc;
        Row ac_loc(local_c_elems, 0.0);
        if (warm_start && c_global.size() == layout.c_total)
        {
            apply_action(c_global, ac_loc);
            #pragma omp parallel for
            for (size_t i = 0; i < local_c_elems; ++i) r_loc[i] = y_loc[i] - ac_loc[i];
        }
        double rel_res = (y_norm > 0.0) ? std::sqrt(local_dot(r_loc, r_loc)) / y_norm : 0.0;
        int iters_done = 0;

        if (rel_res > target_tol)
        {
            Row z_loc(local_c_elems, 0.0);
            apply_preconditioner(blas, solver, layout, lq_pool.data, lq_off, lv_pool.data, lv_off,
                                 r_loc, z_loc, ap_dev, tmp_dev);
            Row p_loc = z_loc;
            Row p_global;
            Row ap_loc(local_c_elems, 0.0);
            double rz = local_dot(r_loc, z_loc);

            for (int it = 1; it <= cfg.max_iter; ++it)
            {
                pack_local_to_global(layout, p_loc, p_global, comm);
                apply_action(p_global, ap_loc);
                const double curv = local_dot(p_loc, ap_loc);
                if (!(curv > 0.0) || !(rz > 0.0))
                {
                    if (!layout.rank)
                        std::printf("RIRS_LINEAR_PCG_STOP,it=%d,curv=%.6e,rz=%.6e,res=%.6e\n",
                                    it, curv, rz, rel_res);
                    break;
                }
                const double alpha = rz / curv;
                #pragma omp parallel for
                for (size_t i = 0; i < local_c_elems; ++i)
                {
                    c_loc[i] += alpha * p_loc[i];
                    r_loc[i] -= alpha * ap_loc[i];
                    ac_loc[i] += alpha * ap_loc[i];
                }
                iters_done = it;
                rel_res = (y_norm > 0.0) ? std::sqrt(local_dot(r_loc, r_loc)) / y_norm : 0.0;
                if (rel_res <= target_tol) break;
                apply_preconditioner(blas, solver, layout, lq_pool.data, lq_off, lv_pool.data, lv_off,
                                     r_loc, z_loc, ap_dev, tmp_dev);
                const double next_rz = local_dot(r_loc, z_loc);
                const double beta = next_rz / rz;
                #pragma omp parallel for
                for (size_t i = 0; i < local_c_elems; ++i) p_loc[i] = z_loc[i] + beta * p_loc[i];
                rz = next_rz;
            }
        }

        pack_local_to_global(layout, c_loc, c_global, comm);
        const double yc = local_dot(y_loc, c_loc);
        const double cac = local_dot(c_loc, ac_loc);
        const double energy = 2.0 * yc - cac;
        if (!layout.rank)
            std::printf("RIRS_LINEAR_FIT,nblocks=%d,active=%zu,resident=%d,iters=%d,res=%.6e,F=%.16g,time=%.6g\n",
                        layout.nblocks, layout.c_total, int(resident), iters_done, rel_res, energy,
                        grid_seconds() - tic);

        q_pool.clear();
        lq_pool.clear();
        lv_pool.clear();
        p_global_dev.clear();
        ap_dev.clear();
        tmp_dev.clear();
        g_tmp.clear();
        q_tmp.clear();
        v_tmp.clear();

        compute_sparse_adjoints(work, g, basis, sample_points, ao_cutoff, layout, cfg, sx, d, c_global,
                                v_blocks, active_v_pool, v_off,
                                g_blocks_host, resident ? &g_pool : nullptr, g_off,
                                h_out, m_blocks, forces);
        return energy;
    }
};
} // namespace linear
} // namespace rirs
#endif
