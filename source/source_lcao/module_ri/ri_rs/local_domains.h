#ifndef ABACUS_RIRS_LOCAL_DOMAINS_H
#define ABACUS_RIRS_LOCAL_DOMAINS_H

#include "config.h"
#include "distribution.h"
#include "sampling.h"
#include "source_base/matrix.h"
#include "source_base/timer.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace rirs
{
struct BlockInfo
{
    std::vector<int> atoms;
    std::vector<int> row_off;
    std::vector<int> col_off;
    int nrows = 0;
    int ncols = 0;
    // Multiplicity of this coefficient block in truncated quadrature domains.
    int domains = 0;
    int shell_domains = 0;
};

struct LinearLayout
{
    GridPlan grid{nullptr};
    int nat = 0;
    int alpha = 0;
    int m = 0;
    int n = 0;
    int p = 0;
    int rank = 0;
    int ranks = 1;
    int nblocks = 0;
    bool clustered = false;
    std::vector<BlockInfo> blocks;
    std::vector<int> atom_block;
    std::vector<int> local_blocks;
    std::vector<int> local_atoms;
    std::vector<std::vector<int>> q_nbrs;
    std::vector<std::vector<int>> quad_nbrs;
    std::vector<size_t> c_offsets;
    size_t c_total = 0;
    int full_domains = 0;

    // A layout lives for one geometry, independently of SCF restarts.
    bool check_coverage();
    bool check_occupations(const ModuleBase::matrix& wg, const Row& wk);
    double shell_fraction(const std::array<const double*, 2>& coefficients, MPI_Comm comm) const;
    bool check_shell(const std::array<const double*, 2>& coefficients, MPI_Comm comm);

    static Points unit_centers(const Geometry& g);
    static std::vector<int> unique_atoms_within(const Geometry& g, const ImageCells& cells,
                                                const Point& center, double radius);
    static void rcb_partition(std::vector<int>& ids, const Points& pts, int r_begin, int r_end,
                              int rank, std::vector<int>& out);
    static LinearLayout build(const Geometry& g, int alpha_in, double cutoff,
                              const LinearConfig& cfg, int rank_in, int ranks_in);

  private:
    bool warned_coverage = false;
    bool warned_occupations = false;
    bool checked_shell = false;
};

namespace linear
{
// Each interpolation atom stores only columns of orbitals reaching its samples.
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
        ModuleBase::timer::Scope timer("SparseX", "build");
        const int nat = layout.nat;
        const int alpha = layout.alpha;
        atoms.clear();
        atoms.resize(nat);
        const Points centers = LinearLayout::unit_centers(g);
        const double bin_width = std::max(cutoff, 4.0);
        const ImageCells cells(g.centers, bin_width);

        #pragma omp parallel for schedule(dynamic)
        for (int a = 0; a < nat; ++a)
        {
            if (!needed[a]) continue;
            AtomX& ax = atoms[a];
            ax.nrows = alpha * g.width(a);
            const int row0 = alpha * g.ao[a];
            double r_pt_max = 0.0;
            for (int r = 0; r < ax.nrows; ++r)
            {
                const double radius = (points[row0 + r] - centers[a]).norm();
                r_pt_max = std::max(r_pt_max, radius);
            }
            const double reach = r_pt_max + cutoff + 1e-9;
            const std::vector<size_t> img_ids = cells.within(g.centers, centers[a], reach);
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
            const size_t area = size_t(ax.nrows) * ax.ncols;
            ax.values.assign(area, 0.0);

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
                    {
                        double* values = ax.values.data() + r + size_t(col0) * ax.nrows;
                        evaluate(basis[g.type[b]], delta, values, ax.nrows);
                    }
                }
            }
        }
    }
};

// Ordered atom list with offsets into a packed AO submatrix.
struct LocalAOs
{
    std::vector<int> atoms;
    std::vector<int> offsets;

    LocalAOs(const Geometry& g, std::vector<int> selected);
    int width() const { return offsets.back(); }
    int column(int atom) const;
    std::vector<int> orbital_map(const Geometry& g) const;
};

LocalAOs ao_union(const Geometry& g, const SparseX& sx, const LinearLayout& layout,
                  const std::vector<int>& blocks);

// Row panels never split an atom. The fit also packs a whole block as one panel.
struct SamplePanel
{
    size_t begin = 0;
    size_t end = 0;
    int first = 0;
    int rows = 0;

    bool next(const SparseX& sx, const BlockInfo& block);
    void pack(const SparseX& sx, const BlockInfo& block, const LocalAOs& orbitals, Row& packed) const;
};

void pack_block_x(const SparseX& sx, const BlockInfo& block, const LocalAOs& orbitals, Row& packed);
} // namespace linear
} // namespace rirs
#endif
