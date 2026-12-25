#ifndef ABACUS_RIRS_LINEAR_PLAN_H
#define ABACUS_RIRS_LINEAR_PLAN_H

#include "image_cells.h"
#include "sample.h"
#include "translations.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace rirs
{
struct LinearConfig
{
    bool enabled = false;
    bool cluster = true;
    double rq = 18.0;
    double ro = 18.0;
    double ridge = 1e-8;
    double tol = 1e-5;
    double force_tol = 1e-6;
    double tail = 3.8;
    int max_iter = 128;

    static double parse_positive(const std::string& token, const char* name)
    {
        const size_t eq = token.find('=');
        if (eq == std::string::npos || eq + 1 >= token.size())
            throw std::invalid_argument(std::string("invalid RI-RS linear option: ") + name);
        const std::string text = token.substr(eq + 1);
        size_t consumed = 0;
        const double value = std::stod(text, &consumed);
        if (consumed != text.size() || !std::isfinite(value) || !(value > 0.0))
            throw std::invalid_argument(std::string("expected positive RI-RS linear value: ") + name);
        return value;
    }

    static int parse_int(const std::string& token, const char* name)
    {
        const size_t eq = token.find('=');
        if (eq == std::string::npos || eq + 1 >= token.size())
            throw std::invalid_argument(std::string("invalid RI-RS linear option: ") + name);
        const std::string text = token.substr(eq + 1);
        size_t consumed = 0;
        const int value = std::stoi(text, &consumed);
        if (consumed != text.size() || value <= 0)
            throw std::invalid_argument(std::string("expected positive RI-RS linear integer: ") + name);
        return value;
    }

    explicit LinearConfig(const char* spec)
    {
        if (!spec || !*spec || std::string(spec) == "0") return;
        enabled = true;
        const std::string input(spec);
        if (input == "1") return;
        size_t start = 0;
        while (start < input.size())
        {
            const size_t next = input.find(':', start);
            const size_t len = (next == std::string::npos) ? (input.size() - start) : (next - start);
            const std::string opt = input.substr(start, len);
            if (opt == "atom") cluster = false;
            else if (opt == "cell" || opt == "cluster" || opt == "1") cluster = true;
            else if (opt.find("rq=") == 0) rq = parse_positive(opt, "rq");
            else if (opt.find("ro=") == 0) ro = parse_positive(opt, "ro");
            else if (opt.find("ridge=") == 0) ridge = parse_positive(opt, "ridge");
            else if (opt.find("tol=") == 0) tol = parse_positive(opt, "tol");
            else if (opt.find("ftol=") == 0) force_tol = parse_positive(opt, "ftol");
            else if (opt.find("tail=") == 0) tail = parse_positive(opt, "tail");
            else if (opt.find("it=") == 0) max_iter = parse_int(opt, "it");
            else throw std::invalid_argument("unknown RIRS_LINEAR option: " + opt);
            if (next == std::string::npos) break;
            start = next + 1;
        }
    }
};

inline LinearConfig linear_config()
{
    return LinearConfig(std::getenv("RIRS_LINEAR"));
}

struct BlockInfo
{
    std::vector<int> atoms;
    std::vector<int> row_off;
    std::vector<int> col_off;
    int nrows = 0;
    int ncols = 0;
};

struct LinearLayout
{
    int nat = 0;
    int alpha = 0;
    int m = 0;
    int n = 0;
    int p = 0;
    int rank = 0;
    int ranks = 1;
    int nblocks = 0;
    bool clustered = false;
    double ro = 18.0;
    std::vector<BlockInfo> blocks;
    std::vector<int> atom_block;
    std::vector<int> atom_in_block;
    std::vector<int> local_blocks;
    std::vector<int> local_atoms;
    std::vector<std::vector<int>> ao_nbrs;
    std::vector<std::vector<int>> q_nbrs;
    std::vector<std::vector<int>> quad_nbrs;
    std::vector<size_t> c_offsets;
    size_t c_total = 0;

    static Points unit_centers(const Geometry& g)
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

    static std::vector<int> unique_atoms_within(const Geometry& g, const ImageCells& cells,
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

    // Assign every atom (including off-lattice defect atoms) to a disjoint block.
    static std::vector<int> partition_atoms(const Geometry& g, const Points& centers,
                                            bool want_cluster, bool anchored, bool& used_cluster)
    {
        const int nat = static_cast<int>(g.type.size());
        std::vector<int> mapping(nat, 0);
        used_cluster = false;
        if (!want_cluster)
        {
            for (int a = 0; a < nat; ++a) mapping[a] = a;
            return mapping;
        }
        TranslationGrid folded;
        if (translation_sites(g, folded, anchored) && folded.cells > 1)
        {
            used_cluster = true;
            const int ncells = folded.cells;
            const double hx = folded.lx / (2.0 * folded.nx);
            const double hy = folded.ly / (2.0 * folded.ny);
            const double hz = folded.lz / (2.0 * folded.nz);
            Point origin;
            if (anchored && !centers.empty())
            {
                origin.x = anchored_origin(centers.front().x, hx);
                origin.y = anchored_origin(centers.front().y, hy);
                origin.z = anchored_origin(centers.front().z, hz);
            }
            for (int a = 0; a < nat; ++a)
            {
                if (folded.cell[a] >= 0)
                {
                    mapping[a] = folded.cell[a];
                    continue;
                }
                const Point rel = centers[a] - origin;
                const long ax = std::lround(rel.x / hx);
                const long ay = std::lround(rel.y / hy);
                const long az = std::lround(rel.z / hz);
                const int wx = wrapped_site(ax, folded.nx) / 2;
                const int wy = wrapped_site(ay, folded.ny) / 2;
                const int wz = wrapped_site(az, folded.nz) / 2;
                mapping[a] = wx + folded.nx * (wy + folded.ny * wz);
            }
            // Compact non-empty block ids while preserving order.
            std::vector<int> remap(ncells, -1);
            int next_id = 0;
            for (int a = 0; a < nat; ++a)
            {
                if (remap[mapping[a]] < 0) remap[mapping[a]] = next_id++;
                mapping[a] = remap[mapping[a]];
            }
            return mapping;
        }
        for (int a = 0; a < nat; ++a) mapping[a] = a;
        return mapping;
    }

    static void rcb_partition(std::vector<int>& ids, const Points& pts, int r_begin, int r_end,
                              int rank, std::vector<int>& out)
    {
        const int n_ranks = r_end - r_begin;
        if (n_ranks <= 1 || ids.empty())
        {
            if (rank >= r_begin && rank < r_end) out = ids;
            return;
        }
        double min_v[3] = {pts[ids[0]].x, pts[ids[0]].y, pts[ids[0]].z};
        double max_v[3] = {min_v[0], min_v[1], min_v[2]};
        for (int id : ids)
        {
            const Point& pt = pts[id];
            for (int d = 0; d < 3; ++d)
            {
                min_v[d] = std::min(min_v[d], pt[d]);
                max_v[d] = std::max(max_v[d], pt[d]);
            }
        }
        int axis = 0;
        if (max_v[1] - min_v[1] > max_v[axis] - min_v[axis]) axis = 1;
        if (max_v[2] - min_v[2] > max_v[axis] - min_v[axis]) axis = 2;
        std::sort(ids.begin(), ids.end(), [&](int u, int v) {
            if (std::abs(pts[u][axis] - pts[v][axis]) > 1e-6) return pts[u][axis] < pts[v][axis];
            return u < v;
        });
        const int left_ranks = n_ranks / 2;
        const size_t split = ids.size() * size_t(left_ranks) / size_t(n_ranks);
        if (rank < r_begin + left_ranks)
        {
            std::vector<int> left_ids(ids.begin(), ids.begin() + split);
            rcb_partition(left_ids, pts, r_begin, r_begin + left_ranks, rank, out);
        }
        else
        {
            std::vector<int> right_ids(ids.begin() + split, ids.end());
            rcb_partition(right_ids, pts, r_begin + left_ranks, r_end, rank, out);
        }
    }

    static LinearLayout build(const Geometry& g, int alpha_in, double cutoff,
                              const LinearConfig& cfg, bool anchored, int rank_in, int ranks_in)
    {
        LinearLayout layout;
        layout.nat = static_cast<int>(g.type.size());
        layout.alpha = alpha_in;
        layout.m = g.ao.back();
        layout.n = dimension(size_t(layout.m) * alpha_in);
        layout.p = g.aux.back();
        layout.rank = rank_in;
        layout.ranks = ranks_in;
        layout.ro = cfg.ro;

        const Points centers = unit_centers(g);
        layout.atom_block = partition_atoms(g, centers, cfg.cluster, anchored, layout.clustered);
        int max_b = -1;
        for (int b : layout.atom_block) max_b = std::max(max_b, b);
        layout.nblocks = max_b + 1;
        layout.blocks.resize(layout.nblocks);
        layout.atom_in_block.resize(layout.nat, 0);
        for (int a = 0; a < layout.nat; ++a)
        {
            const int blk = layout.atom_block[a];
            BlockInfo& info = layout.blocks[blk];
            layout.atom_in_block[a] = static_cast<int>(info.atoms.size());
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

        std::vector<int> atom_order(layout.nat);
        for (int a = 0; a < layout.nat; ++a) atom_order[a] = a;
        rcb_partition(atom_order, centers, 0, ranks_in, rank_in, layout.local_atoms);
        std::sort(layout.local_atoms.begin(), layout.local_atoms.end());

        // Build O(N) minimum-image neighbor lists via ImageCells.
        const double bin_width = std::max(cutoff, 4.0);
        const ImageCells cells(g.centers, bin_width);

        layout.ao_nbrs.resize(layout.nat);
        const double ao_reach = 2.0 * cutoff + 1e-9;
        for (int a = 0; a < layout.nat; ++a)
        {
            layout.ao_nbrs[a] = unique_atoms_within(g, cells, centers[a], ao_reach);
        }

        layout.q_nbrs.resize(layout.nblocks);
        const double q_reach = cfg.rq + 1e-9;
        for (int blk = 0; blk < layout.nblocks; ++blk)
        {
            std::vector<int>& nbrs = layout.q_nbrs[blk];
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
        for (int c = 0; c < layout.nat; ++c)
        {
            const std::vector<int> near_atoms = unique_atoms_within(g, cells, centers[c], o_reach);
            std::vector<int>& nbrs = layout.quad_nbrs[c];
            nbrs.reserve(near_atoms.size());
            for (int a : near_atoms) nbrs.push_back(layout.atom_block[a]);
            std::sort(nbrs.begin(), nbrs.end());
            nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
        }
        return layout;
    }
};
} // namespace rirs
#endif
