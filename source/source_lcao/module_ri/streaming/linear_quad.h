#ifndef ABACUS_RIRS_LINEAR_QUAD_H
#define ABACUS_RIRS_LINEAR_QUAD_H

#include "becke_sampling.h"
#include "fine.h"
#include "linear_sparse_x.h"
#include "orbital_tables.h"
#include <dlfcn.h>

namespace rirs
{
namespace linear
{
typedef void (*LinearQuadBatchFn)(cublasHandle_t, int, int, int, int, int, const double*, const double*,
                                  const double*, const int*, const int*, double*, double*, const double*,
                                  double*, double*, int, const int*, const int*, const int*, const int*,
                                  const size_t*, const double*, double*, double*, double*, bool, bool);
typedef void (*LinearPointRespFn)(int, int, int, const double*, const double*, const double*,
                                  const int*, const double*, double*);

template<class Basis>
void linear_quadrature_pass(const Geometry& g, const Geometry& aux_geom, const ImageCells& aux_cells,
                            const Basis& basis, const Basis& aux_screened, const Points& sample_points,
                            double ao_cutoff, const LinearLayout& layout, const SparseX& sx,
                            const Row& d, const Row* c_packed, Row* y_packed, Row* h_out,
                            Row* forces, std::vector<Row>& quad_cache)
{
    const double tic = grid_seconds();
    const GridPlan& plan = grid_plan();
    const int nat = layout.nat;
    const int m = layout.m;
    const int p = layout.p;
    const int alpha = layout.alpha;
    const bool reverse = (c_packed != nullptr);
    const bool do_ionic = (forces != nullptr);

    QuadratureLibrary work;
    work.open(std::getenv("RIRS_LIB"));
    LinearQuadBatchFn quad_fn = reinterpret_cast<LinearQuadBatchFn>(dlsym(work.lib.get(), "linear_quad_batch"));
    if (!quad_fn) throw std::runtime_error("Missing linear_quad_batch in RIRS_LIB");
    LinearPointRespFn pt_fn = nullptr;
    if (do_ionic)
    {
        pt_fn = reinterpret_cast<LinearPointRespFn>(dlsym(work.lib.get(), "linear_point_response"));
        if (!pt_fn) throw std::runtime_error("Missing linear_point_response in RIRS_LIB");
    }

    Row tables;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    orbital_tables(basis, &aux_screened, aux_geom, plan, tables, offsets, counts);
    Buffer dt;
    dt.load(tables);

    std::vector<RadialShells> quadrature;
    for (const std::string& element : g.species)
    {
        const bool scaled = plan.pruned || plan.map >= GridPlan::m4;
        const double bragg = scaled ? bragg_bohr(element) : 0.0;
        quadrature.emplace_back(plan, g.grid_radius, bragg);
    }

    const Points unit_centers = LinearLayout::unit_centers(g);
    const ImageCells ao_cells(g.centers, std::max(ao_cutoff, 4.0));
    const double max_aux_r = *std::max_element(aux_geom.aux_radius.begin(), aux_geom.aux_radius.end());

    // Pre-build AO-only point-response tables and images if computing forces.
    Row ao_tables;
    std::vector<size_t> ao_tab_off;
    std::vector<int> ao_tab_cnt;
    Buffer ao_dt;
    Buffer force_dev;
    if (do_ionic)
    {
        const Basis* no_aux = nullptr;
        orbital_tables(basis, no_aux, g, plan, ao_tables, ao_tab_off, ao_tab_cnt);
        ao_dt.load(ao_tables);
        Row zero_f(forces->size(), 0.0);
        force_dev.load(zero_f);
    }

    Buffer y_dev;
    Buffer c_dev;
    if (!reverse)
    {
        y_packed->assign(layout.c_total, 0.0);
        y_dev.load(*y_packed);
    }
    else c_dev.load(*c_packed);

    Buffer d_u_dev;
    Buffer x_chunk_dev;
    Buffer xd_act_dev;
    Buffer back_dev;
    Buffer h_sub_dev;
    Buffer dq;
    Buffer di;
    Buffer phi;
    Buffer psi;
    Buffer o_buf;
    Buffer a_buf;
    Buffer grad_dev;
    Buffer pt_xyz_dev;
    Buffer pt_img_dev;
    IntBuffer ao_map_dev;
    IntBuffer aux_map_dev;
    BeckeSampling becke(work.lib.get(), plan, false);

    if (quad_cache.size() != size_t(nat)) quad_cache.resize(nat);

    for (int c : layout.local_atoms)
    {
        const Point& center_c = unit_centers[c];
        Row& pts = quad_cache[c];
        std::unique_ptr<PartitionSites> sites;
        if (pts.empty() || do_ionic) sites.reset(new PartitionSites(g, c, center_c, plan));
        const bool dev_becke = sites && becke.prepare(*sites);
        if (pts.empty())
        {
            const RadialShells& shells = quadrature[g.type[c]];
            if (dev_becke) becke.weights(plan, shells, center_c, false, pts);
            else
            {
                std::vector<Row> rings(plan.nr);
                #pragma omp parallel for schedule(dynamic)
                for (int j = 0; j < plan.nr; ++j)
                {
                    const RadialShell& shell = shells[j];
                    const double r = shell.radius;
                    PartitionPoint sample;
                    for (int k = 0; k < shell.count; ++k)
                    {
                        const Point q = center_c + r * shell.rule->get_grid_coor()[k];
                        const double part = sample.weight<3>(*sites, q, nat, 0.0, nullptr);
                        const double w = part * shell.dr * r * r * shell.rule->get_weight()[k];
                        if (!(std::abs(w) > plan.cut)) continue;
                        rings[j].insert(rings[j].end(), {q.x, q.y, q.z, w});
                    }
                }
                for (const Row& ring : rings) pts.insert(pts.end(), ring.begin(), ring.end());
            }
        }
        const size_t npts = pts.size() / 4;
        if (!npts) continue;

        double r_max = 0.0;
        for (size_t q = 0; q < npts; ++q)
            r_max = std::max(r_max, (Point(pts[4 * q], pts[4 * q + 1], pts[4 * q + 2]) - center_c).norm());

        // Active blocks for Becke atom c.
        const std::vector<int>& blks = layout.quad_nbrs[c];
        if (blks.empty()) continue;
        const int nblk = static_cast<int>(blks.size());
        std::vector<int> blk_rows(nblk);
        std::vector<int> blk_cols(nblk);
        std::vector<int> row_off(nblk);
        std::vector<int> col_off(nblk);
        std::vector<size_t> blk_off(nblk);
        std::vector<int> act_atoms;
        std::vector<int> act_row_off;
        std::vector<int> aux_map(p, -1);
        std::vector<bool> active_aux_atom(nat, false);
        int n_act = 0;
        int p_act = 0;
        for (int k = 0; k < nblk; ++k)
        {
            const int blk = blks[k];
            const BlockInfo& info = layout.blocks[blk];
            blk_rows[k] = info.nrows;
            blk_cols[k] = info.ncols;
            row_off[k] = n_act;
            col_off[k] = p_act;
            blk_off[k] = layout.c_offsets[blk];
            for (size_t ia = 0; ia < info.atoms.size(); ++ia)
            {
                const int a = info.atoms[ia];
                act_atoms.push_back(a);
                act_row_off.push_back(n_act + info.row_off[ia]);
                active_aux_atom[a] = true;
                for (int l = 0; l < g.naux(a); ++l)
                    aux_map[g.aux[a] + l] = p_act + info.col_off[ia] + l;
            }
            n_act += info.nrows;
            p_act += info.ncols;
        }

        // Active AO atoms for Becke atom c (within r_max + ao_cutoff).
        const std::vector<int> ao_atoms =
            LinearLayout::unique_atoms_within(g, ao_cells, center_c, r_max + ao_cutoff + 1e-9);
        if (ao_atoms.empty()) continue;
        std::vector<int> ao_off(ao_atoms.size() + 1, 0);
        std::vector<int> ao_map(m, -1);
        std::vector<bool> active_ao_atom(nat, false);
        for (size_t k = 0; k < ao_atoms.size(); ++k)
        {
            const int b = ao_atoms[k];
            active_ao_atom[b] = true;
            ao_off[k + 1] = ao_off[k] + g.width(b);
            for (int l = 0; l < g.width(b); ++l) ao_map[g.ao[b] + l] = ao_off[k] + l;
        }
        const int m_act = ao_off.back();
        ao_map_dev.load(ao_map);
        aux_map_dev.load(aux_map);

        // Union U of ao_nbrs of all active interpolation atoms.
        std::vector<int> u_atoms;
        for (int a : act_atoms)
            u_atoms.insert(u_atoms.end(), sx.atoms[a].nbr_atoms.begin(), sx.atoms[a].nbr_atoms.end());
        std::sort(u_atoms.begin(), u_atoms.end());
        u_atoms.erase(std::unique(u_atoms.begin(), u_atoms.end()), u_atoms.end());
        std::vector<int> u_off(u_atoms.size() + 1, 0);
        std::vector<int> u_map(nat, -1);
        for (size_t k = 0; k < u_atoms.size(); ++k)
        {
            u_map[u_atoms[k]] = u_off[k];
            u_off[k + 1] = u_off[k] + g.width(u_atoms[k]);
        }
        const int m_u = u_off.back();

        Row d_u_host;
        pack_d_submatrix(d, m, g.ao, u_atoms, u_off, ao_atoms, ao_off, m_u, m_act, d_u_host);
        d_u_dev.load(d_u_host);
        xd_act_dev.reserve(size_t(n_act) * m_act);
        build_xd_act(work.handle, sx, act_atoms, act_row_off, n_act, u_map, m_u, m_act,
                     d_u_dev.data, x_chunk_dev, xd_act_dev.data);

        // Active images (AO images within r_max + R_AO, Aux images of active blocks within r_max + R_aux).
        const double img_reach = r_max + std::max(ao_cutoff, max_aux_r) + 1e-9;
        const std::vector<size_t> cand_imgs = aux_cells.within(aux_geom.centers, center_c, img_reach);
        Row img_data;
        std::vector<int> img_atoms;
        for (size_t j : cand_imgs)
        {
            const int b = aux_geom.images[j].first;
            const int t = aux_geom.type[b];
            const double dist = (aux_geom.centers[j] - center_c).norm();
            const bool need_ao = active_ao_atom[b] && dist <= r_max + aux_geom.ao_radius[t] + 1e-9;
            const bool need_aux = active_aux_atom[b] && dist <= r_max + aux_geom.aux_radius[t] + 1e-9;
            if (!need_ao && !need_aux) continue;
            const double rad = std::max(need_ao ? aux_geom.ao_radius[t] : 0.0,
                                        need_aux ? aux_geom.aux_radius[t] : 0.0);
            const Point& rc = aux_geom.centers[j];
            img_atoms.push_back(b);
            img_data.insert(img_data.end(), {rc.x, rc.y, rc.z, double(offsets[b]), double(counts[b]),
                                             double(std::max(basis[t].size(), aux_screened[t].size()) - 1), rad});
        }
        const int img_count = static_cast<int>(img_atoms.size());
        di.load(img_data);

        if (reverse)
        {
            back_dev.reserve(size_t(n_act) * m_act);
            if (cudaMemset(back_dev.data, 0, size_t(n_act) * m_act * sizeof(double)) != cudaSuccess)
                throw std::runtime_error("RI-RS linear clear back_dev");
        }

        const size_t per_pt = size_t(m_act) + p_act + size_t(reverse ? 2 : 1) * n_act + 5;
        const int tile_limit = sampling_tile_points(0, per_pt, 4096);

        for (size_t start = 0; start < npts; start += tile_limit)
        {
            const int s = std::min<size_t>(tile_limit, npts - start);
            dq.reserve(size_t(4) * s);
            if (cudaMemcpy(dq.data, pts.data() + size_t(4) * start, size_t(4) * s * sizeof(double),
                           cudaMemcpyHostToDevice) != cudaSuccess)
                throw std::runtime_error("RI-RS linear point tile upload");
            phi.reserve(size_t(s) * m_act);
            psi.reserve(size_t(s) * p_act);
            o_buf.reserve(size_t(s) * n_act);
            if (reverse) a_buf.reserve(size_t(s) * n_act);
            if (do_ionic) grad_dev.reserve(size_t(s) + size_t(3) * img_count);

            // Reverse pass (for H_exx during SCF, or for 4 * back * D during Force).
            quad_fn(work.handle, n_act, m_act, p_act, s, img_count, dq.data, di.data, dt.data,
                    ao_map_dev.data, aux_map_dev.data, phi.data, psi.data, xd_act_dev.data,
                    o_buf.data, reverse ? a_buf.data : nullptr, nblk, blk_rows.data(), blk_cols.data(),
                    row_off.data(), col_off.data(), blk_off.data(), reverse ? c_dev.data : nullptr,
                    reverse ? nullptr : y_dev.data, reverse ? back_dev.data : nullptr, nullptr,
                    reverse, false);

            if (do_ionic)
            {
                quad_fn(work.handle, n_act, m_act, p_act, s, img_count, dq.data, di.data, dt.data,
                        ao_map_dev.data, aux_map_dev.data, phi.data, psi.data, xd_act_dev.data,
                        o_buf.data, a_buf.data, nblk, blk_rows.data(), blk_cols.data(),
                        row_off.data(), col_off.data(), blk_off.data(), c_dev.data, nullptr, nullptr,
                        grad_dev.data, true, true);
                const int skip = dev_becke ? s : 0;
                if (dev_becke) becke.accumulate(s, nat, dq.data, grad_dev.data, *forces);
                Row bars(size_t(s) + size_t(3) * img_count - skip);
                if (cudaMemcpy(bars.data(), grad_dev.data + skip, bars.size() * sizeof(double),
                               cudaMemcpyDeviceToHost) != cudaSuccess)
                    throw std::runtime_error("RI-RS linear ionic download");
                for (int i = 0; i < img_count; ++i)
                {
                    const double* ic = img_data.data() + size_t(7) * i;
                    const Point sep = Point(ic[0], ic[1], ic[2]) - center_c;
                    const size_t base = size_t(s - skip) + size_t(3) * i;
                    add_image_force(*forces, nat, c, img_atoms[i], sep,
                                    Point(bars[base], bars[base + 1], bars[base + 2]));
                }
                if (!dev_becke) partition_force<3>(nat, *sites, s, pts.data() + 4 * start, bars.data(), *forces);
            }
        }

        if (reverse && h_out)
        {
            contract_back_to_h(work.handle, sx, act_atoms, act_row_off, n_act, u_atoms, u_off, u_map, m_u,
                               ao_atoms, ao_off, m_act, g.ao, m, back_dev.data, x_chunk_dev, h_sub_dev, *h_out);
        }
        if (do_ionic)
        {
            // Contribute 4 * back_act * D_U^T directly to sampling_gradient on GPU!
            std::vector<int> u_ao_map(m, -1);
            for (size_t k = 0; k < u_atoms.size(); ++k)
            {
                const int b = u_atoms[k];
                for (int l = 0; l < g.width(b); ++l) u_ao_map[g.ao[b] + l] = u_off[k] + l;
            }
            ao_map_dev.load(u_ao_map);
            const int strain_off = forces->size() > size_t(3) * nat ? 3 * nat : 0;
            const double four = 4.0;
            const double zero = 0.0;
            const int chunk_cap = 2048;
            Row xyz;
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
                const int base_row = act_row_off[a_begin];
                x_chunk_dev.reserve(size_t(rows) * m_u);
                if (cublasDgemm(work.handle, CUBLAS_OP_N, CUBLAS_OP_T, rows, m_u, m_act, &four,
                                back_dev.data + base_row, n_act, d_u_dev.data, m_u, &zero,
                                x_chunk_dev.data, rows) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear back*D GEMM");
                std::vector<size_t> chunk_imgs;
                xyz.clear();
                xyz.reserve(size_t(7) * rows);
                for (size_t idx = a_begin; idx < a_end; ++idx)
                {
                    const int a = act_atoms[idx];
                    const std::vector<size_t> near_imgs =
                        ao_cells.within(g.centers, unit_centers[a], 2.0 * ao_cutoff + 1e-9);
                    chunk_imgs.insert(chunk_imgs.end(), near_imgs.begin(), near_imgs.end());
                    const int r0 = alpha * g.ao[a];
                    const int na = alpha * g.width(a);
                    const Point& ca = unit_centers[a];
                    for (int r = 0; r < na; ++r)
                    {
                        const Point& q = sample_points[r0 + r];
                        xyz.insert(xyz.end(), {q.x, q.y, q.z, double(a), ca.x, ca.y, ca.z});
                    }
                }
                std::sort(chunk_imgs.begin(), chunk_imgs.end());
                chunk_imgs.erase(std::unique(chunk_imgs.begin(), chunk_imgs.end()), chunk_imgs.end());
                Row pt_imgs;
                for (size_t j : chunk_imgs)
                {
                    const int b = g.images[j].first;
                    if (u_map[b] < 0) continue;
                    const int t = g.type[b];
                    const Point& r = g.centers[j];
                    const double lmax = double(basis[t].size() - 1);
                    const double reach = std::min(ao_cutoff, g.ao_radius[t]);
                    pt_imgs.insert(pt_imgs.end(), {r.x, r.y, r.z, double(ao_tab_off[b]), double(ao_tab_cnt[b]),
                                                   lmax, reach, double(b)});
                }
                const int pt_img_cnt = static_cast<int>(pt_imgs.size() / 8);
                pt_img_dev.load(pt_imgs);
                pt_xyz_dev.load(xyz);
                pt_fn(rows, pt_img_cnt, strain_off, pt_xyz_dev.data, pt_img_dev.data, ao_dt.data,
                      ao_map_dev.data, x_chunk_dev.data, force_dev.data);
                a_begin = a_end;
            }
        }
    }

    if (!reverse)
    {
        if (cudaMemcpy(y_packed->data(), y_dev.data, y_packed->size() * sizeof(double),
                       cudaMemcpyDeviceToHost) != cudaSuccess)
            throw std::runtime_error("RI-RS linear Y download");
    }
    if (do_ionic)
    {
        Row pt_partial(forces->size(), 0.0);
        if (cudaMemcpy(pt_partial.data(), force_dev.data, pt_partial.size() * sizeof(double),
                       cudaMemcpyDeviceToHost) != cudaSuccess)
            throw std::runtime_error("RI-RS linear point response download");
        for (size_t i = 0; i < forces->size(); ++i) (*forces)[i] += pt_partial[i];
    }

    const char* tag = do_ionic ? "linear_ionic_grid" : (reverse ? "linear_reverse_grid" : "linear_grid");
    std::printf("RIRS_IO,%s,%d,%.9g,0\n", tag, layout.rank, grid_seconds() - tic);
}
} // namespace linear
} // namespace rirs
#endif
