#ifndef ABACUS_RIRS_LINEAR_FOCK_H
#define ABACUS_RIRS_LINEAR_FOCK_H

#include "linear_blocks.h"

namespace rirs
{
namespace linear
{
// H enters the Gamma Hamiltonian only through -(H + H^T). Its two
// orientations may be generated on different ranks, or requested on just one.
inline AtomPairs fock_pairs(const AtomPairs &present, const AtomPairs &products)
{
    AtomPairs pairs(present.rows.size());
    for (size_t b = 0; b < present.rows.size(); ++b)
    {
        for (int a : present.rows[b])
        {
            if (!products.contains(a, b) && !products.contains(b, a))
            {
                continue;
            }
            if (a <= int(b))
            {
                pairs.rows[b].push_back(a);
            }
            else
            {
                pairs.rows[a].push_back(b);
            }
        }
    }
    for (std::vector<int> &column : pairs.rows)
    {
        std::sort(column.begin(), column.end());
        column.erase(std::unique(column.begin(), column.end()), column.end());
    }
    return pairs;
}

class FockBlocks
{
    const std::vector<int> &ao;
    BlockOffsets local;
    BlockOffsets global;
    std::vector<double> partial;

  public:
    static void assign(
        const AtomBlock &ab,
        const double *src,
        int na,
        int nb,
        bool transpose,
        SpinBlocks &out)
    {
        const int a = transpose ? ab.b : ab.a;
        const int b = transpose ? ab.a : ab.b;
        const SpinBlocks::iterator left = out.find(a);
        if (left == out.end())
        {
            return;
        }
        const AtomCell origin = {b, {0, 0, 0}};
        const SpinBlocks::mapped_type::iterator right = left->second.find(origin);
        if (right == left->second.end())
        {
            return;
        }
        RI::Tensor<double> &block = right->second;
        for (int j = 0; j < nb; ++j)
        {
            for (int i = 0; i < na; ++i)
            {
                const double element = src[i + size_t(na) * j];
                if (!std::isfinite(element))
                {
                    throw std::runtime_error("nonfinite RI-RS exchange matrix");
                }
                if (transpose)
                {
                    block(j, i) = element;
                }
                else
                {
                    block(i, j) = element;
                }
            }
        }
    }

    FockBlocks(const std::vector<int> &orbitals, const AtomPairs &requested, const AtomPairs &products)
        : ao(orbitals),
          local(orbitals, requested, [&](int a, int b) { return products.contains(a, b) || products.contains(b, a); }),
          global(orbitals, requested, [](int, int) { return true; })
    {
    }

    size_t elements() const { return local.elements; }

    void accumulate(
        const std::vector<int> &rows,
        const std::vector<int> &row_off,
        const std::vector<int> &columns,
        const std::vector<int> &col_off,
        size_t first,
        size_t last,
        const double *panel)
    {
        if (partial.empty())
        {
            partial.resize(local.elements);
        }
        // Separate sweeps keep writes disjoint when both orientations
        // occur in the same rectangular contraction.
        for (int transpose = 0; transpose < 2; ++transpose)
        {
#pragma omp parallel for schedule(static)
            for (size_t jc = first; jc < last; ++jc)
            {
                const int b = columns[jc];
                const int nb = col_off[jc + 1] - col_off[jc];
                const int c0 = col_off[jc] - col_off[first];
                for (size_t ir = 0; ir < rows.size(); ++ir)
                {
                    const int a = rows[ir];
                    if ((a > b) != bool(transpose))
                    {
                        continue;
                    }
                    const AtomBlock *ab = transpose ? local.find(b, a) : local.find(a, b);
                    if (!ab)
                    {
                        continue;
                    }
                    const int na = row_off[ir + 1] - row_off[ir];
                    double *dst = partial.data() + ab->offset;
                    for (int j = 0; j < nb; ++j)
                    {
                        const double *src = panel + row_off[ir] + size_t(row_off.back()) * (c0 + j);
                        if (transpose)
                        {
                            for (int i = 0; i < na; ++i)
                            {
                                dst[j + size_t(nb) * i] += src[i];
                            }
                        }
                        else
                        {
                            for (int i = 0; i < na; ++i)
                            {
                                dst[i + size_t(na) * j] += src[i];
                            }
                        }
                    }
                }
            }
        }
    }

    void finish(const SpinBlocks &spin, MPI_Comm comm, SpinBlocks &out) const
    {
        finish(spin, comm, out, [](const AtomBlock &, size_t, const double *) {});
    }

    const BlockOffsets &support() const { return global; }

    template <class Record>
    void finish(
        const SpinBlocks &spin,
        MPI_Comm comm,
        SpinBlocks &out,
        Record record) const
    {
        for (const SpinBlocks::value_type &left : spin)
        {
            const int a = left.first;
            const size_t na = ao[a + 1] - ao[a];
            for (const SpinBlocks::mapped_type::value_type &right : left.second)
            {
                const int b = right.first.first;
                const size_t nb = ao[b + 1] - ao[b];
                RI::Tensor<double> &block = out[a][{b, {0, 0, 0}}];
                if (block.empty())
                {
                    block = RI::Tensor<double>({na, nb});
                }
            }
        }
        std::vector<double> panel;
        global.panels(
            [&](size_t begin, size_t end, size_t start, size_t length)
            {
                panel.assign(length, 0.0);
                for (size_t k = begin; k < end; ++k)
                {
                    const AtomBlock &ab = global.blocks[k];
                    const AtomBlock *src = local.find(ab.a, ab.b);
                    if (!src || partial.empty())
                    {
                        continue;
                    }
                    const size_t area = size_t(ao[ab.a + 1] - ao[ab.a]) * (ao[ab.b + 1] - ao[ab.b]);
                    std::copy_n(partial.data() + src->offset, area, panel.data() + (ab.offset - start));
                }
                sum_matrix(panel.data(), length, comm);
                for (size_t k = begin; k < end; ++k)
                {
                    const AtomBlock &ab = global.blocks[k];
                    double *src = panel.data() + (ab.offset - start);
                    const int na = ao[ab.a + 1] - ao[ab.a];
                    const int nb = ao[ab.b + 1] - ao[ab.b];
                    if (ab.a == ab.b)
                    {
                        for (int j = 0; j < nb; ++j)
                        {
                            for (int i = 0; i <= j; ++i)
                            {
                                const size_t ij = i + size_t(na) * j;
                                const size_t ji = j + size_t(na) * i;
                                const double element = -src[ij] - src[ji];
                                src[ij] = element;
                                src[ji] = element;
                            }
                        }
                    }
                    else
                    {
                        const size_t area = size_t(na) * nb;
                        for (size_t i = 0; i < area; ++i)
                        {
                            src[i] = -src[i];
                        }
                    }
                    record(ab, k, src);
                    assign(ab, src, na, nb, false, out);
                    if (ab.a != ab.b)
                    {
                        assign(ab, src, na, nb, true, out);
                    }
                }
            });
    }
};
} // namespace linear
} // namespace rirs
#endif
