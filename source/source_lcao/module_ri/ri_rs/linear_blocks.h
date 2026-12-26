#ifndef ABACUS_RIRS_LINEAR_BLOCKS_H
#define ABACUS_RIRS_LINEAR_BLOCKS_H

#include "distribution.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_shared_memory.h"
#include <RI/global/Tensor.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace rirs
{
namespace linear
{
using AtomCell = std::pair<int, std::array<int, 3>>;
using SpinBlocks = std::map<int, std::map<AtomCell, RI::Tensor<double>>>;

// Sorted rows per column atom. Keep directed pairs until the Fock projection:
// even at Gamma, an individual rank's input need not contain the transpose.
struct AtomPairs
{
    std::vector<std::vector<int>> rows;

    explicit AtomPairs(size_t nat) : rows(nat) {}

    void include(const std::vector<int> &left, const std::vector<int> &right)
    {
        std::vector<int> merged;
        for (int b : right)
        {
            std::vector<int> &column = rows[b];
            if (column.size() == rows.size())
            {
                continue;
            }
            merged.clear();
            std::set_union(column.begin(), column.end(), left.begin(), left.end(), std::back_inserter(merged));
            column.swap(merged);
        }
    }

    bool contains(int a, int b) const { return std::binary_search(rows[b].begin(), rows[b].end(), a); }

    AtomPairs collective(MPI_Comm comm) const
    {
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("rirs", comm);
        AtomPairs all(rows.size());
        // Exchange sparse indices, including empty columns, in the same order on
        // every rank. Never reduce two rank-local arrays just because sizes agree.
        std::vector<int> indices;
        for (int owner = 0; owner < world.size(); ++owner)
        {
            if (owner == world.rank())
            {
                indices.clear();
                for (const std::vector<int> &column : rows)
                {
                    const int count = dimension(column.size());
                    indices.push_back(count);
                    indices.insert(indices.end(), column.begin(), column.end());
                }
            }
            int length = dimension(indices.size());
            Parallel::bcast_int(length, world, owner);
            indices.resize(length);
            Parallel::bcast_int(indices.data(), length, world, owner);
            size_t first = 0;
            std::vector<int> merged;
            for (std::vector<int> &column : all.rows)
            {
                const size_t count = indices[first++];
                merged.clear();
                std::set_union(
                    column.begin(), column.end(), indices.begin() + first, indices.begin() + first + count,
                    std::back_inserter(merged));
                column.swap(merged);
                first += count;
            }
        }
        return all;
    }
};

inline AtomPairs density_pairs(const SpinBlocks &spin, size_t nat, MPI_Comm comm)
{
    AtomPairs pairs(nat);
    for (const SpinBlocks::value_type &left : spin)
    {
        for (const SpinBlocks::mapped_type::value_type &right : left.second)
        {
            std::vector<int> &column = pairs.rows[right.first.first];
            if (column.empty() || column.back() != left.first)
            {
                column.push_back(left.first);
            }
        }
    }
    return pairs.collective(comm);
}

struct AtomBlock
{
    int a;
    int b;
    size_t offset;
};

struct BlockOffsets
{
    std::vector<AtomBlock> blocks;
    std::vector<size_t> first;
    size_t elements = 0;

    template <class Select>
    BlockOffsets(const std::vector<int> &ao, const AtomPairs &pairs, Select select)
    {
        first.push_back(0);
        for (size_t b = 0; b < pairs.rows.size(); ++b)
        {
            for (int a : pairs.rows[b])
            {
                if (!select(a, int(b)))
                {
                    continue;
                }
                blocks.push_back({a, int(b), elements});
                elements += size_t(ao[a + 1] - ao[a]) * (ao[b + 1] - ao[b]);
            }
            first.push_back(blocks.size());
        }
    }

    const AtomBlock *find(int a, int b) const
    {
        const std::vector<AtomBlock>::const_iterator end = blocks.begin() + first[b + 1];
        const std::vector<AtomBlock>::const_iterator it = std::lower_bound(
            blocks.begin() + first[b], end, a, [](const AtomBlock &ab, int row) { return ab.a < row; });
        return it != end && it->a == a ? &*it : nullptr;
    }

    // A reduction is at most 8 MiB unless one atomic block is larger.
    template <class Visit>
    void panels(Visit visit) const
    {
        size_t begin = 0;
        while (begin < blocks.size())
        {
            size_t end = begin + 1;
            const size_t start = blocks[begin].offset;
            while (end < blocks.size() && blocks[end].offset - start < (1u << 20))
            {
                ++end;
            }
            const size_t stop = end < blocks.size() ? blocks[end].offset : elements;
            const size_t length = stop - start;
            visit(begin, end, start, length);
            begin = end;
        }
    }
};

// All ranks participate in each reduction using private scratch. Only the
// designated node rank publishes a panel into the read-only MPI window.
class NodeValues
{
    std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> shared;
    std::vector<double> owned;

  public:
    const double *data() const { return shared ? shared->data() : owned.data(); }
    size_t size() const { return shared ? shared->size() : owned.size(); }
    int sharing_ranks() const { return shared ? shared->node_size() : 1; }

    template <class Assemble>
    void publish(size_t count, MPI_Comm comm, Assemble assemble)
    {
        const Parallel_Common::SharedMemoryContext sharing(comm);
        shared.reset();
        shared = sharing.build_parallel(
            count, count,
            [&](double *out, int rank, int ranks)
            {
                if (!out)
                {
                    owned.resize(count);
                    out = owned.data();
                }
                assemble(out, rank, ranks);
            });
    }
};

struct DensityBlocks
{
    BlockOffsets index;
    NodeValues values;

    DensityBlocks(
        const std::vector<int> &ao,
        const SpinBlocks &spin,
        const AtomPairs &present,
        const AtomPairs &needed,
        MPI_Comm comm)
        : index(ao, present, [&](int a, int b) { return needed.contains(a, b); })
    {
        values.publish(
            index.elements, comm,
            [&](double *out, int rank, int ranks)
            {
                std::vector<double> panel;
                int owner = 0;
                index.panels(
                    [&](size_t begin, size_t end, size_t start, size_t length)
                    {
                        panel.assign(length, 0.0);
                        for (size_t k = begin; k < end; ++k)
                        {
                            const AtomBlock &ab = index.blocks[k];
                            const SpinBlocks::const_iterator left = spin.find(ab.a);
                            if (left == spin.end())
                            {
                                continue;
                            }
                            const int na = ao[ab.a + 1] - ao[ab.a];
                            const int nb = ao[ab.b + 1] - ao[ab.b];
                            double *column = panel.data() + (ab.offset - start);
                            const int lo = std::numeric_limits<int>::min();
                            const AtomCell first = {ab.b, {lo, lo, lo}};
                            SpinBlocks::mapped_type::const_iterator it = left->second.lower_bound(first);
                            for (; it != left->second.end() && it->first.first == ab.b; ++it)
                            {
                                for (int i = 0; i < na; ++i)
                                {
                                    for (int j = 0; j < nb; ++j)
                                    {
                                        column[i + size_t(na) * j] += it->second(i, j);
                                    }
                                }
                            }
                        }
                        sum_matrix(panel.data(), length, comm);
                        if (owner == rank)
                        {
                            std::copy_n(panel.data(), length, out + start);
                        }
                        owner = (owner + 1) % ranks;
                    });
            });
    }

    void pack(
        const std::vector<int> &row_atoms,
        const std::vector<int> &row_off,
        const std::vector<int> &col_atoms,
        const std::vector<int> &col_off,
        size_t first,
        size_t last,
        std::vector<double> &panel) const
    {
        const size_t nrow = row_atoms.size();
        rectangle(row_atoms, row_off, col_atoms, col_off, 0, nrow, first, last, panel);
    }

    void pack_rows(
        const std::vector<int> &row_atoms,
        const std::vector<int> &row_off,
        const std::vector<int> &col_atoms,
        const std::vector<int> &col_off,
        size_t first,
        size_t last,
        std::vector<double> &panel) const
    {
        const size_t ncol = col_atoms.size();
        rectangle(row_atoms, row_off, col_atoms, col_off, first, last, 0, ncol, panel);
    }

  private:
    void rectangle(
        const std::vector<int> &row_atoms,
        const std::vector<int> &row_off,
        const std::vector<int> &col_atoms,
        const std::vector<int> &col_off,
        size_t top,
        size_t bottom,
        size_t first,
        size_t last,
        std::vector<double> &panel) const
    {
        const int rows = row_off[bottom] - row_off[top];
        panel.resize(size_t(rows) * (col_off[last] - col_off[first]));
#pragma omp parallel for schedule(static)
        for (size_t jc = first; jc < last; ++jc)
        {
            const int b = col_atoms[jc];
            const int nb = col_off[jc + 1] - col_off[jc];
            const int c0 = col_off[jc] - col_off[first];
            for (size_t ir = top; ir < bottom; ++ir)
            {
                const int na = row_off[ir + 1] - row_off[ir];
                const AtomBlock *ab = index.find(row_atoms[ir], b);
                for (int j = 0; j < nb; ++j)
                {
                    double *dst = panel.data() + (row_off[ir] - row_off[top]) + size_t(rows) * (c0 + j);
                    if (ab)
                    {
                        std::copy_n(values.data() + ab->offset + size_t(na) * j, na, dst);
                    }
                    else
                    {
                        std::fill_n(dst, na, 0.0);
                    }
                }
            }
        }
    }
};
} // namespace linear
} // namespace rirs
#endif
