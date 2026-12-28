#include "local_fit.h"
#include "distributed_matrix.h"
#include "distribution.h"
#include "sampling.h"
#include "kernels.h"
#include "gpu.h"
#include "quadrature.h"
#include <algorithm>
#include <memory>
#include <numeric>
#include <utility>

namespace rirs
{
namespace linear
{
double omitted_density(const LinearLayout& layout, const std::vector<SpinBlocks>& spins, MPI_Comm comm)
{
    double weight[2] = {};
    for (const SpinBlocks& spin : spins)
        for (const SpinBlocks::value_type& left : spin)
        {
            const std::vector<int>& near = layout.q_nbrs[layout.atom_block[left.first]];
            for (const SpinBlocks::mapped_type::value_type& right : left.second)
            {
                const int b = layout.atom_block[right.first.first];
                const RI::Tensor<double>& block = right.second;
                const double* begin = block.ptr();
                const double* end = begin + block.get_shape_all();
                const double norm = std::inner_product(begin, end, begin, 0.);
                weight[0] += norm;
                if (!std::binary_search(near.begin(), near.end(), b)) weight[1] += norm;
            }
        }
    sum_matrix(weight, 2, comm);
    return weight[0] > 0. ? std::sqrt(weight[1] / weight[0]) : 0.;
}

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
                             const SparseX& sx, const DensityBlocks& d, const NodeValues& c_global,
                             const BlockPCGSolver& factors, const SparseBlocks& gram,
                             FockBlocks* h_out, SparseBlocks* m_blocks, Row* forces)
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
            Row sub;
            ao_panels(uh.offsets, [&](size_t first, size_t last, int width) {
                const size_t area = size_t(m_ug) * width;
                h_sub_dev.reserve(area);
                const double* u = ug_dev.data + size_t(ng) * uh.offsets[first];
                if (cublasDgemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, m_ug, width, ng, &one,
                                xg_dev.data, ng, u, ng, &zero, h_sub_dev.data, m_ug) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local adjoint XtU GEMM");
                sub.resize(area);
                distributed::download(sub.data(), h_sub_dev.data, area);
                h_out->accumulate(ug.atoms, ug.offsets, uh.atoms, uh.offsets, first, last, sub.data());
            });
        }
        if (forces)
        {
            const size_t area = size_t(ng) * m_ug;
            h_sub_dev.reserve(area);
            const double four = 4.0;
            Row density;
            ao_panels(ug.offsets, [&](size_t first, size_t last, int width) {
                d.pack(uh.atoms, uh.offsets, ug.atoms, ug.offsets, first, last, density);
                d_sub_dev.load(density);
                double* dst = h_sub_dev.data + size_t(ng) * ug.offsets[first];
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, width, m_uh, &four,
                                ug_dev.data, ng, d_sub_dev.data, m_uh, &zero, dst, ng) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local adjoint 4uD GEMM");
            });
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

} // namespace linear
} // namespace rirs
