#include "local_fit.h"
#include "becke_sampling.h"
#include "distributed_matrix.h"
#include "distribution.h"
#include "sampling.h"
#include "partition.h"
#include "kernels.h"
#include "gpu.h"
#include "quadrature.h"
#include <algorithm>
#include <memory>
#include <utility>

namespace rirs
{
namespace linear
{
void PointResponse::prepare(const Geometry& g, const LocalBasis& basis, const GridPlan& plan, size_t count)
{
    const LocalBasis* no_aux = nullptr;
    Row host;
    orbital_tables(basis, no_aux, g, plan, host, offsets, counts);
    tables.load(host);
    const Row zeros(count, 0.0);
    gradient.load(zeros);
    const size_t force_count = 3 * g.type.size();
    strain_offset = count > force_count ? dimension(force_count) : 0;
}

void PointResponse::accumulate(const Geometry& g, const LocalBasis& basis, const Points& samples, int alpha,
                               const Points& centers, const ImageCells& cells, double cutoff,
                               const BlockInfo& active, const SamplePanel& panel, const LocalAOs& orbitals,
                               const double* bars)
{
    std::vector<size_t> neighbors;
    Row points;
    const size_t fields = size_t(7) * panel.rows;
    points.reserve(fields);
    const double radius = 2.0 * cutoff + 1e-9;
    for (size_t idx = panel.begin; idx < panel.end; ++idx)
    {
        const int atom = active.atoms[idx];
        const Point& center = centers[atom];
        const std::vector<size_t> nearby = cells.within(g.centers, center, radius);
        neighbors.insert(neighbors.end(), nearby.begin(), nearby.end());
        const int first = alpha * g.ao[atom];
        const int count = alpha * g.width(atom);
        for (int i = 0; i < count; ++i)
        {
            const Point& q = samples[first + i];
            points.insert(points.end(), {q.x, q.y, q.z, double(atom), center.x, center.y, center.z});
        }
    }
    std::sort(neighbors.begin(), neighbors.end());
    neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
    Row descriptors;
    for (size_t j : neighbors)
    {
        const int b = g.images[j].first;
        if (orbitals.column(b) < 0) continue;
        const int t = g.type[b];
        const Point& r = g.centers[j];
        const double top = double(basis[t].size()) - 1;
        const double reach = std::min(cutoff, g.ao_radius[t]);
        descriptors.insert(descriptors.end(), {r.x, r.y, r.z, double(offsets[b]), double(counts[b]),
                                                top, reach, double(b)});
    }
    const size_t image_count = descriptors.size() / 8;
    const int count = dimension(image_count);
    images.load(descriptors);
    xyz.load(points);
    linear_point_response(panel.rows, count, strain_offset, xyz.data, images.data, tables.data,
                          ao_map.data, bars, gradient.data);
}

void PointResponse::add_to(Row& forces) const
{
    Row partial(forces.size());
    distributed::download(partial.data(), gradient.data, partial.size());
    for (size_t i = 0; i < forces.size(); ++i) forces[i] += partial[i];
}

void compute_sparse_adjoints(cublasHandle_t blas, const Geometry& g, const LocalBasis& basis,
                             const Points& sample_points, double ao_cutoff,
                             const LinearLayout& layout, const LinearConfig& cfg,
                             const SparseX& sx, const Row& d, const Row& c_global,
                             const BlockPCGSolver& factors, const SparseBlocks& gram,
                             Row* h_out, SparseBlocks* m_blocks, Row* forces)
{
    const int nlocal = static_cast<int>(layout.local_blocks.size());
    if (m_blocks)
    {
        m_blocks->resize(nlocal);
        for (int lg = 0; lg < nlocal; ++lg)
            (*m_blocks)[lg].resize(layout.q_nbrs[layout.local_blocks[lg]].size());
    }

    PointResponse response;
    Points centers;
    std::unique_ptr<ImageCells> cells;
    if (forces)
    {
        const GridPlan& plan = layout.grid;
        response.prepare(g, basis, plan, forces->size());
        centers = LinearLayout::unit_centers(g);
        const double bin_width = std::max(ao_cutoff, 4.0);
        cells.reset(new ImageCells(g.centers, bin_width));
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
        const LocalAOs ug = ao_union(g, sx, layout, {blk_g});
        const LocalAOs uh = ao_union(g, sx, layout, nbrs);
        const int m_ug = ug.width();
        const int m_uh = uh.width();
        const int ng = info_g.nrows;
        const int pg = info_g.ncols;
        const size_t area_g = size_t(ng) * pg;
        const size_t area_u = size_t(ng) * m_uh;
        const double* cg = c_global.data() + layout.c_offsets[blk_g];
        cg_dev.reserve(area_g);
        distributed::upload(cg_dev.data, cg, area_g);
        ug_dev.reserve(area_u);

        Row xh_host;
        for (size_t k = 0; k < nbrs.size(); ++k)
        {
            const int blk_h = nbrs[k];
            const BlockInfo& info_h = layout.blocks[blk_h];
            const int nh = info_h.nrows;
            const int ph = info_h.ncols;
            const bool diagonal = blk_h == blk_g;
            const size_t area_h = size_t(nh) * ph;
            const size_t area_q = size_t(ng) * nh;
            const size_t area_v = size_t(pg) * ph;
            const size_t area_tmp = size_t(ng) * ph;
            const double* ch = c_global.data() + layout.c_offsets[blk_h];
            ch_dev.reserve(area_h);
            distributed::upload(ch_dev.data, ch, area_h);
            const double* v_ptr = factors.v_pool.read(lg, k, factors.v_blocks, v_dev);
            tmp_dev.reserve(area_tmp);
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, ph, pg, &one,
                            cg_dev.data, ng, v_ptr, pg, &zero, tmp_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj CV GEMM");
            w_dev.reserve(area_q);
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, ng, nh, ph, &one,
                            tmp_dev.data, ng, ch_dev.data, nh, &zero, w_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj CVCt GEMM");
            const double* g_ptr = factors.gram_pool.read(lg, k, gram, g_dev);
            linear_gram_adjoint(ng, nh, diagonal, cfg.ridge, g_ptr, w_dev.data);
            pack_block_x(sx, info_h, uh, xh_host);
            xh_dev.load(xh_host);
            const double beta = k ? one : zero;
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, m_uh, nh, &one,
                            w_dev.data, ng, xh_dev.data, nh, &beta, ug_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear adj WX GEMM");
            if (m_blocks)
            {
                q_dev.reserve(area_q);
                linear_square_gram(ng, nh, diagonal, cfg.ridge, g_ptr, q_dev.data);
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, ph, nh, &one,
                                q_dev.data, ng, ch_dev.data, nh, &zero, tmp_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear adj QC GEMM");
                v_dev.reserve(area_v);
                if (cublasDgemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, pg, ph, ng, &minus_one,
                                cg_dev.data, ng, tmp_dev.data, ng, &zero, v_dev.data, pg) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS linear adj CtQC GEMM");
                (*m_blocks)[lg][k].resize(area_v);
                distributed::download((*m_blocks)[lg][k].data(), v_dev.data, area_v);
            }
        }

        if (h_out)
        {
            Row xg_host;
            pack_block_x(sx, info_g, ug, xg_host);
            xg_dev.load(xg_host);
            const size_t area = size_t(m_ug) * m_uh;
            h_sub_dev.reserve(area);
            if (cublasDgemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, m_ug, m_uh, ng, &one,
                            xg_dev.data, ng, ug_dev.data, ng, &zero, h_sub_dev.data, m_ug) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS local adjoint XtU GEMM");
            Row sub(area);
            distributed::download(sub.data(), h_sub_dev.data, area);
            scatter_exchange(g, sub, ug, uh, *h_out);
        }
        if (forces)
        {
            const Row density = pack_density(g, d, uh, ug);
            d_sub_dev.load(density);
            const size_t area = size_t(ng) * m_ug;
            h_sub_dev.reserve(area);
            const double four = 4.0;
            if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, m_ug, m_uh, &four,
                            ug_dev.data, ng, d_sub_dev.data, m_uh, &zero, h_sub_dev.data, ng) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS local adjoint 4uD GEMM");
            const std::vector<int> mapping = ug.orbital_map(g);
            response.ao_map.load(mapping);
            SamplePanel panel;
            panel.end = info_g.atoms.size();
            panel.rows = ng;
            response.accumulate(g, basis, sample_points, layout.alpha, centers, *cells, ao_cutoff,
                                info_g, panel, ug, h_sub_dev.data);
        }
    }
    if (forces) response.add_to(*forces);
}

void linear_quadrature_pass(const Geometry& g, const ImageCells& aux_cells,
                            const LocalBasis& basis, const LocalBasis& aux_screened, const Points& sample_points,
                            double ao_cutoff, const LinearLayout& layout, const SparseX& sx,
                            const Row& d, const Row* c_packed, Row* y_packed, Row* h_out,
                            Row* forces, std::vector<Row>& quad_cache)
{
    const GridPlan& plan = layout.grid;
    const int nat = layout.nat;
    const bool reverse = c_packed != nullptr;
    const bool do_ionic = forces != nullptr;
    BlasHandle work;
    Row tables;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    orbital_tables(basis, &aux_screened, g, plan, tables, offsets, counts);
    Buffer dt;
    dt.load(tables);

    const std::vector<RadialShells> quadrature = radial_shells(g, plan);
    const Points unit_centers = LinearLayout::unit_centers(g);
    const double bin_width = std::max(ao_cutoff, 4.0);
    const ImageCells ao_cells(g.centers, bin_width);
    const double max_aux_r = *std::max_element(g.aux_radius.begin(), g.aux_radius.end());

    PointResponse response;
    if (do_ionic) response.prepare(g, basis, plan, forces->size());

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
    DeviceBuffer<int> ao_map_dev;
    DeviceBuffer<int> aux_map_dev;
    BeckeSampling becke(plan, false);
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
            becke.screen<3>(plan, shells, *sites, center_c, nat, 0, 1, false, dev_becke, pts);
        }
        const size_t npts = pts.size() / 4;
        if (!npts) continue;

        double r_max = 0.0;
        for (size_t q = 0; q < npts; ++q)
        {
            const Point point(pts[4 * q], pts[4 * q + 1], pts[4 * q + 2]);
            const double radius = (point - center_c).norm();
            r_max = std::max(r_max, radius);
        }

        // Active blocks for Becke atom c.
        const std::vector<int>& blks = layout.quad_nbrs[c];
        if (blks.empty()) continue;
        const int nblk = static_cast<int>(blks.size());
        std::vector<int> blk_rows(nblk);
        std::vector<int> blk_cols(nblk);
        std::vector<int> row_off(nblk);
        std::vector<int> col_off(nblk);
        std::vector<size_t> blk_off(nblk);
        BlockInfo active;
        std::vector<int> aux_map(layout.p, -1);
        for (int k = 0; k < nblk; ++k)
        {
            const int blk = blks[k];
            const BlockInfo& info = layout.blocks[blk];
            blk_rows[k] = info.nrows;
            blk_cols[k] = info.ncols;
            row_off[k] = active.nrows;
            col_off[k] = active.ncols;
            blk_off[k] = layout.c_offsets[blk];
            for (size_t ia = 0; ia < info.atoms.size(); ++ia)
            {
                const int a = info.atoms[ia];
                const int first = active.nrows + info.row_off[ia];
                active.atoms.push_back(a);
                active.row_off.push_back(first);
                for (int l = 0; l < g.naux(a); ++l)
                    aux_map[g.aux[a] + l] = active.ncols + info.col_off[ia] + l;
            }
            active.nrows += info.nrows;
            active.ncols += info.ncols;
        }
        const int n_act = active.nrows;
        const int p_act = active.ncols;
        const double reach = r_max + ao_cutoff + 1e-9;
        std::vector<int> atoms = LinearLayout::unique_atoms_within(g, ao_cells, center_c, reach);
        if (atoms.empty()) continue;
        const LocalAOs ao(g, std::move(atoms));
        const int m_act = ao.width();
        const std::vector<int> ao_map = ao.orbital_map(g);
        ao_map_dev.load(ao_map);
        aux_map_dev.load(aux_map);

        const LocalAOs orbitals = ao_union(g, sx, layout, blks);
        const int m_u = orbitals.width();
        const Row density = pack_density(g, d, orbitals, ao);
        d_u_dev.load(density);
        const size_t xd_count = size_t(n_act) * m_act;
        xd_act_dev.reserve(xd_count);
        contract_samples(work.handle, sx, active, orbitals, m_act, d_u_dev.data, x_chunk_dev,
                         xd_act_dev.data, false);

        const double img_reach = r_max + std::max(ao_cutoff, max_aux_r) + 1e-9;
        const std::vector<size_t> cand_imgs = aux_cells.within(g.centers, center_c, img_reach);
        Row img_data;
        std::vector<int> img_atoms;
        for (size_t j : cand_imgs)
        {
            const int b = g.images[j].first;
            const int t = g.type[b];
            const double dist = (g.centers[j] - center_c).norm();
            const bool need_ao = ao.column(b) >= 0 && dist <= r_max + g.ao_radius[t] + 1e-9;
            const int block = layout.atom_block[b];
            const bool included = std::binary_search(blks.begin(), blks.end(), block);
            const bool need_aux = included && dist <= r_max + g.aux_radius[t] + 1e-9;
            if (!need_ao && !need_aux) continue;
            const double left = need_ao ? g.ao_radius[t] : 0.0;
            const double right = need_aux ? g.aux_radius[t] : 0.0;
            const double rad = std::max(left, right);
            const double top = double(std::max(basis[t].size(), aux_screened[t].size())) - 1;
            const Point& rc = g.centers[j];
            img_atoms.push_back(b);
            img_data.insert(img_data.end(), {rc.x, rc.y, rc.z, double(offsets[b]), double(counts[b]), top, rad});
        }
        const int img_count = dimension(img_atoms.size());
        di.load(img_data);
        if (reverse)
        {
            back_dev.reserve(xd_count);
            const size_t bytes = checked_product(xd_count, sizeof(double));
            if (cudaMemset(back_dev.data, 0, bytes) != cudaSuccess)
                throw std::runtime_error("RI-RS local back clear");
        }

        const size_t per_pt = size_t(m_act) + p_act + size_t(reverse ? 2 : 1) * n_act + 5;
        const int tile_limit = sampling_tile_points(0, per_pt, 4096);
        for (size_t start = 0; start < npts; start += tile_limit)
        {
            const size_t remaining = npts - start;
            const int s = std::min<size_t>(tile_limit, remaining);
            const size_t point_count = size_t(4) * s;
            const double* tile = pts.data() + 4 * start;
            dq.reserve(point_count);
            distributed::upload(dq.data, tile, point_count);
            const size_t sample_count = size_t(s) * n_act;
            const size_t ao_count = size_t(s) * m_act;
            const size_t aux_count = size_t(s) * p_act;
            const size_t grad_count = size_t(s) + size_t(3) * img_count;
            phi.reserve(ao_count);
            psi.reserve(aux_count);
            o_buf.reserve(sample_count);
            if (reverse) a_buf.reserve(sample_count);
            if (do_ionic) grad_dev.reserve(grad_count);

            // Ionic pairs scale O by four. The same call accumulates back before overwriting phi.
            linear_quad_batch(work.handle, n_act, m_act, p_act, s, img_count, dq.data, di.data, dt.data,
                              ao_map_dev.data, aux_map_dev.data, phi.data, psi.data, xd_act_dev.data,
                              o_buf.data, a_buf.data, nblk, blk_rows.data(), blk_cols.data(),
                              row_off.data(), col_off.data(), blk_off.data(), c_dev.data, y_dev.data,
                              back_dev.data, grad_dev.data, reverse, do_ionic);

            if (do_ionic)
            {
                const int skip = dev_becke ? s : 0;
                if (dev_becke) becke.accumulate(s, nat, dq.data, grad_dev.data, *forces);
                const size_t length = grad_count - skip;
                Row bars(length);
                const double* src = grad_dev.data + skip;
                distributed::download(bars.data(), src, length);
                for (int i = 0; i < img_count; ++i)
                {
                    const double* ic = img_data.data() + size_t(7) * i;
                    const Point sep = Point(ic[0], ic[1], ic[2]) - center_c;
                    const size_t base = size_t(s - skip) + size_t(3) * i;
                    const Point gradient(bars[base], bars[base + 1], bars[base + 2]);
                    add_image_force(*forces, nat, c, img_atoms[i], sep, gradient);
                }
                if (!dev_becke) partition_force<3>(nat, *sites, s, tile, bars.data(), *forces);
            }
        }

        if (reverse && h_out)
        {
            const size_t area = size_t(m_u) * m_act;
            h_sub_dev.reserve(area);
            contract_samples(work.handle, sx, active, orbitals, m_act, back_dev.data, x_chunk_dev,
                             h_sub_dev.data, true);
            Row sub(area);
            distributed::download(sub.data(), h_sub_dev.data, area);
            scatter_exchange(g, sub, orbitals, ao, *h_out);
        }
        if (do_ionic)
        {
            const double four = 4.0;
            const double zero = 0.0;
            const std::vector<int> map = orbitals.orbital_map(g);
            response.ao_map.load(map);
            SamplePanel panel;
            while (panel.next(sx, active))
            {
                const size_t area = size_t(panel.rows) * m_u;
                const double* back = back_dev.data + panel.first;
                x_chunk_dev.reserve(area);
                if (cublasDgemm(work.handle, CUBLAS_OP_N, CUBLAS_OP_T, panel.rows, m_u, m_act, &four,
                                back, n_act, d_u_dev.data, m_u, &zero,
                                x_chunk_dev.data, panel.rows) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local back times D");
                response.accumulate(g, basis, sample_points, layout.alpha, unit_centers, ao_cells,
                                    ao_cutoff, active, panel, orbitals, x_chunk_dev.data);
            }
        }
    }

    if (!reverse) distributed::download(y_packed->data(), y_dev.data, y_packed->size());
    if (do_ionic) response.add_to(*forces);
}
} // namespace linear
} // namespace rirs
