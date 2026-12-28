#include "local_domains.h"
#include "distribution.h"
#include "source_base/tool_quit.h"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <map>
#include <numeric>
#include <sstream>
#include <utility>

namespace rirs
{
Points LinearLayout::unit_centers(const Geometry& g)
{
    const int nat = static_cast<int>(g.type.size());
    Points out(nat);
    for (size_t j = 0; j < g.images.size(); ++j)
    {
        const Image& im = g.images[j];
        if (im.second == std::array<int, 3>{0, 0, 0}) out[im.first] = g.centers[j];
    }
    return out;
}

std::vector<int> LinearLayout::unique_atoms_within(const Geometry& g, const ImageCells& cells,
                                            const Point& center, double radius)
{
    const std::vector<size_t> ids = cells.within(g.centers, center, radius);
    std::vector<int> atoms;
    atoms.reserve(ids.size());
    for (size_t j : ids) atoms.push_back(g.images[j].first);
    std::sort(atoms.begin(), atoms.end());
    atoms.erase(std::unique(atoms.begin(), atoms.end()), atoms.end());
    return atoms;
}

namespace
{
// A fully covered domain saves no quadrature blocks. Count such domains
// rather than treating a large but still truncated neighborhood as dense.
constexpr double dense_domain_fraction = 0.70;
// Ignore smearing tails within one percent of an empty or full band.
constexpr double occupation_margin = 0.01;
// Measure the outer 15% of ro by the closest periodic image of each block.
constexpr double shell_start = 0.85;
// Squared norm in truncated domains. BTO-135 at ro=18 gave 11.76%,
// while water-24 at ro=8 gave 17.03% with the same rq=18.
constexpr double shell_threshold = 0.15;

using AtomIterator = std::vector<int>::iterator;

// Use the same spatial ordering for local clusters and rank ownership.
void bisect(AtomIterator first, AtomIterator last, const Points& pts, int begin, int end,
            int rank, std::vector<int>& result)
{
    if (first == last) return;
    if (end - begin == 1)
    {
        if (rank == begin) result.assign(first, last);
        else if (rank < 0)
            for (AtomIterator it = first; it != last; ++it) result[*it] = begin;
        return;
    }
    double min_v[3] = {pts[*first].x, pts[*first].y, pts[*first].z};
    double max_v[3] = {min_v[0], min_v[1], min_v[2]};
    for (AtomIterator it = first; it != last; ++it)
    {
        const Point& pt = pts[*it];
        for (int d = 0; d < 3; ++d)
        {
            if (!std::isfinite(pt[d])) throw std::invalid_argument("RI-RS nonfinite partition coordinate");
            min_v[d] = std::min(min_v[d], pt[d]);
            max_v[d] = std::max(max_v[d], pt[d]);
        }
    }
    int axis = 0;
    if (max_v[1] - min_v[1] > max_v[axis] - min_v[axis]) axis = 1;
    if (max_v[2] - min_v[2] > max_v[axis] - min_v[axis]) axis = 2;
    std::sort(first, last, [&](int u, int v) {
        if (pts[u][axis] != pts[v][axis]) return pts[u][axis] < pts[v][axis];
        return u < v;
    });
    const int middle = begin + (end - begin) / 2;
    const size_t size = last - first;
    const size_t left = size * (middle - begin) / (end - begin);
    const AtomIterator split = first + left;
    if (rank < middle) bisect(first, split, pts, begin, middle, rank, result);
    if (rank < 0 || rank >= middle) bisect(split, last, pts, middle, end, rank, result);
}

// Keep the original block count for repeated compositions. A single
// species or a non-repeating composition keeps one block per atom.
int cluster_count(const Geometry& g)
{
    const int nat = g.type.size();
    std::map<int, int> population;
    for (int type : g.type) ++population[type];
    int count = nat;
    for (const std::pair<const int, int>& item : population) count = std::min(count, item.second);
    if (count < 2 || nat % count) return nat;
    return count;
}
} // namespace

void LinearLayout::rcb_partition(std::vector<int>& ids, const Points& pts, int r_begin, int r_end,
                                 int rank, std::vector<int>& out)
{
    out.clear();
    if (rank >= r_begin && rank < r_end)
        bisect(ids.begin(), ids.end(), pts, r_begin, r_end, rank, out);
}

LinearLayout LinearLayout::build(const Geometry& g, int alpha_in, double cutoff,
                          const LinearConfig& cfg, int rank_in, int ranks_in)
{
    ModuleBase::timer::Scope timer("LinearLayout", "build");
    LinearLayout layout;
    layout.nat = static_cast<int>(g.type.size());
    layout.alpha = alpha_in;
    layout.m = g.ao.back();
    const size_t samples = size_t(layout.m) * alpha_in;
    layout.n = dimension(samples);
    layout.p = g.aux.back();
    layout.rank = rank_in;
    layout.ranks = ranks_in;

    const Points centers = unit_centers(g);
    std::vector<int> atom_order(layout.nat);
    std::iota(atom_order.begin(), atom_order.end(), 0);
    layout.atom_block = atom_order;
    layout.nblocks = cfg.cluster ? cluster_count(g) : layout.nat;
    layout.clustered = layout.nblocks < layout.nat;
    if (layout.clustered)
    {
        constexpr int all_blocks = -1;
        bisect(atom_order.begin(), atom_order.end(), centers, 0, layout.nblocks, all_blocks, layout.atom_block);
    }
    layout.blocks.resize(layout.nblocks);
    for (int a = 0; a < layout.nat; ++a)
    {
        const int blk = layout.atom_block[a];
        BlockInfo& info = layout.blocks[blk];
        info.atoms.push_back(a);
        info.row_off.push_back(info.nrows);
        info.col_off.push_back(info.ncols);
        info.nrows += alpha_in * g.width(a);
        info.ncols += g.naux(a);
    }

    layout.c_offsets.resize(layout.nblocks + 1, 0);
    for (int blk = 0; blk < layout.nblocks; ++blk)
    {
        const size_t area = checked_product(size_t(layout.blocks[blk].nrows),
                                            size_t(layout.blocks[blk].ncols));
        if (area > std::numeric_limits<size_t>::max() - layout.c_offsets[blk])
            throw std::overflow_error("RI-RS coefficient count exceeds address space");
        layout.c_offsets[blk + 1] = layout.c_offsets[blk] + area;
    }
    layout.c_total = layout.c_offsets.back();

    // Assign blocks and atoms via 3D recursive coordinate bisection for minimal per-rank halos.
    Points blk_centers(layout.nblocks);
    std::vector<int> blk_order(layout.nblocks);
    for (int blk = 0; blk < layout.nblocks; ++blk)
    {
        blk_order[blk] = blk;
        blk_centers[blk] = centers[layout.blocks[blk].atoms.front()];
    }
    rcb_partition(blk_order, blk_centers, 0, ranks_in, rank_in, layout.local_blocks);
    std::sort(layout.local_blocks.begin(), layout.local_blocks.end());

    rcb_partition(atom_order, centers, 0, ranks_in, rank_in, layout.local_atoms);
    std::sort(layout.local_atoms.begin(), layout.local_atoms.end());

    // Derive the Gram and quadrature neighborhoods from the same periodic images.
    const double bin_width = std::max(cutoff, 4.0);
    const ImageCells cells(g.centers, bin_width);

    layout.q_nbrs.resize(layout.nblocks);
    const double q_reach = cfg.rq + 1e-9;
    for (int blk = 0; blk < layout.nblocks; ++blk)
    {
        std::vector<int>& nbrs = layout.q_nbrs[blk];
        if (std::isinf(cfg.rq))
        {
            nbrs.resize(layout.nblocks);
            std::iota(nbrs.begin(), nbrs.end(), 0);
            continue;
        }
        nbrs.push_back(blk);
        for (int a : layout.blocks[blk].atoms)
        {
            const std::vector<int> near_atoms = unique_atoms_within(g, cells, centers[a], q_reach);
            for (int b : near_atoms) nbrs.push_back(layout.atom_block[b]);
        }
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    }
    // Symmetrize q_nbrs defensively against floating-point boundary ties.
    for (int blk = 0; blk < layout.nblocks; ++blk)
    {
        for (int other : layout.q_nbrs[blk])
        {
            std::vector<int>& back = layout.q_nbrs[other];
            if (!std::binary_search(back.begin(), back.end(), blk))
            {
                back.push_back(blk);
                std::sort(back.begin(), back.end());
            }
        }
    }

    layout.quad_nbrs.resize(layout.nat);
    const double o_reach = cfg.ro + 1e-9;
    const double inner = shell_start * cfg.ro;
    const double inner_squared = inner * inner;
    const double unseen = std::numeric_limits<double>::infinity();
    std::vector<double> nearest(layout.nblocks, unseen);
    for (int c = 0; c < layout.nat; ++c)
    {
        const std::vector<size_t> images = cells.within(g.centers, centers[c], o_reach);
        std::vector<int>& nbrs = layout.quad_nbrs[c];
        for (size_t j : images)
        {
            const int b = layout.atom_block[g.images[j].first];
            if (nearest[b] == unseen) nbrs.push_back(b);
            const double distance_squared = (g.centers[j] - centers[c]).norm2();
            nearest[b] = std::min(nearest[b], distance_squared);
        }
        std::sort(nbrs.begin(), nbrs.end());
        const bool full = nbrs.size() == layout.blocks.size();
        if (full) ++layout.full_domains;
        for (int b : nbrs)
        {
            if (!full)
            {
                ++layout.blocks[b].domains;
                if (nearest[b] >= inner_squared) ++layout.blocks[b].shell_domains;
            }
            nearest[b] = unseen;
        }
    }
    layout.check_coverage();
    return layout;
}

bool LinearLayout::check_coverage()
{
    if (rank || warned_coverage || !nat) return false;
    const double coverage = double(full_domains) / nat;
    if (coverage < dense_domain_fraction) return false;
    warned_coverage = true;
    std::ostringstream message;
    message << 100. * coverage << "% of quadrature domains cover all auxiliary blocks. "
            << "For small cells, dense mode avoids iterative fitting overhead.";
    const std::string warning = message.str();
    ModuleBase::WARNING("RI-RS linear", warning);
    return true;
}

bool LinearLayout::check_occupations(const ModuleBase::matrix& wg, const Row& wk)
{
    if (rank || warned_occupations) return false;
    // Occupy stores wg = wk * occupation. wk includes the spin degeneracy.
    for (int k = 0; k < wg.nr && size_t(k) < wk.size(); ++k)
    {
        if (!(wk[k] > 0.)) continue;
        for (int band = 0; band < wg.nc; ++band)
        {
            const double fraction = wg(k, band) / wk[k];
            if (fraction > occupation_margin && fraction < 1. - occupation_margin)
            {
                warned_occupations = true;
                std::ostringstream message;
                message << "Partial occupation (" << fraction << "). In metals, algebraic density-matrix "
                        << "decay can cause real-space truncation error. Consider dense mode or larger rq and ro.";
                const std::string warning = message.str();
                ModuleBase::WARNING("RI-RS linear", warning);
                return true;
            }
        }
    }
    return false;
}

double LinearLayout::shell_fraction(const std::array<const double*, 2>& coefficients, MPI_Comm comm) const
{
    // C is block diagonal. Each retained (quadrature center, block) pair
    // uses the same C_b, so accumulate its squared norm once on its PCG owner.
    double norms[2] = {};
    for (int b : local_blocks)
    {
        double squared = 0.;
        for (const double* c : coefficients)
        {
            if (!c) continue;
            for (size_t i = c_offsets[b]; i < c_offsets[b + 1]; ++i) squared += c[i] * c[i];
        }
        norms[0] += squared * blocks[b].shell_domains;
        norms[1] += squared * blocks[b].domains;
    }
    sum_matrix(norms, 2, comm);
    return norms[1] > 0. ? norms[0] / norms[1] : 0.;
}

bool LinearLayout::check_shell(const std::array<const double*, 2>& coefficients, MPI_Comm comm)
{
    if (checked_shell || full_domains == nat) return false;
    checked_shell = true;
    const double fraction = shell_fraction(coefficients, comm);
    if (rank || !(fraction >= shell_threshold)) return false;
    std::ostringstream message;
    message << 100. * fraction << "% of the squared coefficient norm in truncated domains lies in the outer "
            << "shell of ro. Consider larger rq and ro or dense mode.";
    const std::string warning = message.str();
    ModuleBase::WARNING("RI-RS linear", warning);
    return true;
}

namespace linear
{
LocalAOs::LocalAOs(const Geometry& g, std::vector<int> selected)
{
    atoms.swap(selected);
    offsets.reserve(atoms.size() + 1);
    offsets.push_back(0);
    for (int a : atoms)
    {
        const int next = offsets.back() + g.width(a);
        offsets.push_back(next);
    }
}

int LocalAOs::column(int atom) const
{
    const std::vector<int>::const_iterator it = std::lower_bound(atoms.begin(), atoms.end(), atom);
    if (it == atoms.end() || *it != atom) return -1;
    return offsets[it - atoms.begin()];
}

std::vector<int> LocalAOs::orbital_map(const Geometry& g) const
{
    std::vector<int> mapping(g.ao.back(), -1);
    for (size_t i = 0; i < atoms.size(); ++i)
    {
        const int atom = atoms[i];
        for (int j = 0; j < g.width(atom); ++j) mapping[g.ao[atom] + j] = offsets[i] + j;
    }
    return mapping;
}

LocalAOs ao_union(const Geometry& g, const SparseX& sx, const LinearLayout& layout,
                  const std::vector<int>& blocks)
{
    std::vector<int> atoms;
    for (int block : blocks)
    {
        for (int a : layout.blocks[block].atoms)
        {
            const std::vector<int>& neighbors = sx.atoms[a].nbr_atoms;
            atoms.insert(atoms.end(), neighbors.begin(), neighbors.end());
        }
    }
    std::sort(atoms.begin(), atoms.end());
    atoms.erase(std::unique(atoms.begin(), atoms.end()), atoms.end());
    return LocalAOs(g, std::move(atoms));
}

bool SamplePanel::next(const SparseX& sx, const BlockInfo& block)
{
    constexpr int max_rows = 2048;
    if (end == block.atoms.size()) return false;
    begin = end;
    first = block.row_off[begin];
    rows = 0;
    while (end < block.atoms.size())
    {
        const int count = sx.atoms[block.atoms[end]].nrows;
        if (rows && count > max_rows - rows) break;
        rows += count;
        ++end;
    }
    return true;
}

void SamplePanel::pack(const SparseX& sx, const BlockInfo& block, const LocalAOs& orbitals, Row& packed) const
{
    const size_t count = size_t(rows) * orbitals.width();
    packed.assign(count, 0.0);
    #pragma omp parallel for schedule(dynamic)
    for (size_t idx = begin; idx < end; ++idx)
    {
        const AtomX& ax = sx.atoms[block.atoms[idx]];
        const int r0 = block.row_off[idx] - first;
        for (size_t k = 0; k < ax.nbr_atoms.size(); ++k)
        {
            const int col = orbitals.column(ax.nbr_atoms[k]);
            const int width = ax.col_off[k + 1] - ax.col_off[k];
            for (int j = 0; j < width; ++j)
            {
                const double* src = ax.values.data() + size_t(ax.col_off[k] + j) * ax.nrows;
                double* dst = packed.data() + r0 + size_t(col + j) * rows;
                std::copy_n(src, ax.nrows, dst);
            }
        }
    }
}

void pack_block_x(const SparseX& sx, const BlockInfo& block, const LocalAOs& orbitals, Row& packed)
{
    SamplePanel all;
    all.end = block.atoms.size();
    all.rows = block.nrows;
    all.pack(sx, block, orbitals, packed);
}
} // namespace linear
} // namespace rirs
