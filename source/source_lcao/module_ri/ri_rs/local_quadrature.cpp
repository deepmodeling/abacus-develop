#include "local_fit.h"
#include "linear_coefficients.h"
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
void prepare_grid(const Geometry& g, double cutoff, const LinearLayout& layout, const SparseX& sx,
                  std::vector<GridSupport>& cache, AtomPairs& products)
{
    const GridPlan& plan = layout.grid;
    const std::vector<RadialShells> quadrature = radial_shells(g, plan);
    const Points centers = LinearLayout::unit_centers(g);
    const double bin = std::max(cutoff, 4.0);
    const ImageCells cells(g.centers, bin);
    BeckeSampling becke(plan, false);
    cache.reserve(layout.local_atoms.size());
    for (int c : layout.local_atoms)
    {
        if (layout.quad_nbrs[c].empty()) continue;
        const Point& center = centers[c];
        const PartitionSites sites(g, c, center, plan);
        const bool gpu = becke.prepare(sites);
        const RadialShells& shells = quadrature[g.type[c]];
        Row points;
        becke.screen<3>(plan, shells, sites, center, layout.nat, 0, 1, gpu, points);
        if (points.empty()) continue;
        double radius = 0.;
        for (size_t q = 0; q < points.size(); q += 4)
        {
            const Point p(points[q], points[q + 1], points[q + 2]);
            const double distance = (p - center).norm();
            radius = std::max(radius, distance);
        }
        const double reach = radius + cutoff + 1e-9;
        std::vector<int> atoms = LinearLayout::unique_atoms_within(g, cells, center, reach);
        if (atoms.empty()) continue;
        const LocalAOs rows = ao_union(g, sx, layout, layout.quad_nbrs[c]);
        const LocalAOs columns(g, std::move(atoms));
        products.include(rows.atoms, columns.atoms);
        cache.emplace_back(c, rows, columns);
        cache.back().points.swap(points);
        cache.back().radius = radius;
    }
}

void linear_quadrature_pass(const Geometry& g, const ImageCells& aux_cells,
                            const LocalBasis& basis, const LocalBasis& aux_screened, const Points& sample_points,
                            double ao_cutoff, const LinearLayout& layout, const SparseX& sx,
                            const DensityBlocks& d, const NodeValues* c_packed, Row* y_packed, FockBlocks* h_out,
                            Row* forces, const std::vector<GridSupport>& quad_cache, MPI_Comm comm)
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

    const Points unit_centers = LinearLayout::unit_centers(g);
    const double bin_width = std::max(ao_cutoff, 4.0);
    const ImageCells ao_cells(g.centers, bin_width);
    const double max_aux_r = *std::max_element(g.aux_radius.begin(), g.aux_radius.end());

    PointResponse response;
    if (do_ionic) response.prepare(g, basis, plan, forces->size());

    Buffer y_dev;
    Buffer c_dev;
    if (!reverse) y_dev.zero(layout.c_total);
    else
    {
        c_dev.reserve(layout.c_total);
        distributed::upload(c_dev.data, c_packed->data(), layout.c_total);
    }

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

    for (const GridSupport& domain : quad_cache)
    {
        const int c = domain.atom;
        const Point& center_c = unit_centers[c];
        const Row& pts = domain.points;
        const size_t npts = pts.size() / 4;
        const double r_max = domain.radius;
        std::unique_ptr<PartitionSites> sites;
        if (do_ionic) sites.reset(new PartitionSites(g, c, center_c, plan));
        const bool dev_becke = sites && becke.prepare(*sites);

        // Active blocks for Becke atom c.
        const std::vector<int>& blks = layout.quad_nbrs[c];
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
        const LocalAOs& ao = domain.columns;
        const int m_act = ao.width();
        const std::vector<int> ao_map = ao.orbital_map(g);
        ao_map_dev.load(ao_map);
        aux_map_dev.load(aux_map);

        const LocalAOs& orbitals = domain.rows;
        const int m_u = orbitals.width();
        const size_t xd_count = size_t(n_act) * m_act;
        xd_act_dev.reserve(xd_count);
        domain.device_panels(layout.m, [&](size_t first, size_t last, int width) {
            domain.upload(d, first, last, d_u_dev);
            double* dst = xd_act_dev.data + size_t(n_act) * ao.offsets[first];
            contract_samples(work.handle, sx, active, orbitals, width, d_u_dev.data, x_chunk_dev, dst, false);
        });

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
            Row sub;
            const int limit = transfer_columns(m_u);
            domain.device_panels(layout.m, [&](size_t first, size_t last, int width) {
                const size_t area = size_t(m_u) * width;
                h_sub_dev.reserve(area);
                const double* src = back_dev.data + size_t(n_act) * ao.offsets[first];
                contract_samples(work.handle, sx, active, orbitals, width, src, x_chunk_dev, h_sub_dev.data, true);
                column_panels(ao.offsets, first, last, limit, [&](size_t begin, size_t end, int count) {
                    const size_t length = size_t(m_u) * count;
                    const double* tile = h_sub_dev.data + size_t(m_u) * (ao.offsets[begin] - ao.offsets[first]);
                    sub.resize(length);
                    distributed::download(sub.data(), tile, length);
                    h_out->accumulate(orbitals.atoms, orbitals.offsets, ao.atoms, ao.offsets, begin, end, sub.data());
                });
            });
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
                Row density;
                ao_panels(orbitals.offsets, [&](size_t first, size_t last, int width) {
                    d.pack_rows(orbitals.atoms, orbitals.offsets, ao.atoms, ao.offsets, first, last, density);
                    d_u_dev.load(density);
                    double* dst = x_chunk_dev.data + size_t(panel.rows) * orbitals.offsets[first];
                    if (cublasDgemm(work.handle, CUBLAS_OP_N, CUBLAS_OP_T, panel.rows, width, m_act, &four,
                                    back, n_act, d_u_dev.data, width, &zero, dst, panel.rows) != CUBLAS_STATUS_SUCCESS)
                        throw std::runtime_error("RI-RS local back times D");
                });
                response.accumulate(g, basis, sample_points, layout.alpha, unit_centers, ao_cells,
                                    ao_cutoff, active, panel, orbitals, x_chunk_dev.data);
            }
        }
    }

    if (!reverse)
    {
        CoefficientPanels::reduce_y(layout, comm, [&](size_t first, size_t length, double* dst) {
            const double* src = y_dev.data + first;
            distributed::download(dst, src, length);
        }, *y_packed);
    }
    if (do_ionic) response.add_to(*forces);
}
} // namespace linear
} // namespace rirs
