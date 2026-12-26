#ifndef ABACUS_RIRS_LINEAR_MIXING_H
#define ABACUS_RIRS_LINEAR_MIXING_H

#include "linear_fock.h"
#include "source_base/module_mixing/broyden_mixing.h"
#include <climits>
#include <memory>
#include <numeric>

namespace rirs
{
namespace linear
{
// Every rank sees the same reduced Fock panels. Stripe the upper triangle
// over ranks before storing history, independently of the BLACS distribution.
struct OperatorSlice
{
    std::vector<double> values;
    std::vector<size_t> diagonal;
    std::vector<BlockOffsets> spins;
    std::vector<int> ao;
    size_t rank;
    size_t ranks;

    OperatorSlice(const std::vector<int> &orbitals, int id, int count) : ao(orbitals), rank(id), ranks(count)
    {
        // Keep ranks with no assigned elements in the mixing collectives.
        values.push_back(0.);
    }

    void record(const AtomBlock &ab, size_t k, const double *panel)
    {
        if (k % ranks != rank)
        {
            return;
        }
        const int na = ao[ab.a + 1] - ao[ab.a];
        const int nb = ao[ab.b + 1] - ao[ab.b];
        for (int j = 0; j < nb; ++j)
        {
            const int stop = ab.a == ab.b ? j + 1 : na;
            for (int i = 0; i < stop; ++i)
            {
                if (ab.a == ab.b && i == j)
                {
                    diagonal.push_back(values.size());
                }
                values.push_back(panel[i + size_t(na) * j]);
            }
        }
    }

    double inner_product(const double *a, const double *b, MPI_Comm comm) const
    {
        double dot = 2. * std::inner_product(a, a + values.size(), b, 0.);
        for (size_t i : diagonal)
        {
            dot -= a[i] * b[i];
        }
        Parallel_Common::reduce_data(&dot, 1, comm);
        return dot;
    }

    void distribute(std::vector<SpinBlocks> &out, MPI_Comm comm) const
    {
        size_t pos = 1;
        std::vector<double> panel;
        for (size_t s = 0; s < spins.size(); ++s)
        {
            const BlockOffsets &spin = spins[s];
            spin.panels(
                [&](size_t begin, size_t end, size_t start, size_t length)
                {
                    panel.assign(length, 0.);
                    for (size_t k = begin; k < end; ++k)
                    {
                        if (k % ranks != rank)
                        {
                            continue;
                        }
                        const AtomBlock &ab = spin.blocks[k];
                        const int na = ao[ab.a + 1] - ao[ab.a];
                        const int nb = ao[ab.b + 1] - ao[ab.b];
                        double *dst = panel.data() + (ab.offset - start);
                        for (int j = 0; j < nb; ++j)
                        {
                            const int stop = ab.a == ab.b ? j + 1 : na;
                            for (int i = 0; i < stop; ++i)
                            {
                                dst[i + size_t(na) * j] = values[pos++];
                                if (ab.a == ab.b)
                                {
                                    dst[j + size_t(na) * i] = dst[i + size_t(na) * j];
                                }
                            }
                        }
                    }
                    sum_matrix(panel.data(), length, comm);
                    for (size_t k = begin; k < end; ++k)
                    {
                        const AtomBlock &ab = spin.blocks[k];
                        const int na = ao[ab.a + 1] - ao[ab.a];
                        const int nb = ao[ab.b + 1] - ao[ab.b];
                        const double *src = panel.data() + (ab.offset - start);
                        FockBlocks::assign(ab, src, na, nb, false, out[s]);
                        if (ab.a != ab.b)
                        {
                            FockBlocks::assign(ab, src, na, nb, true, out[s]);
                        }
                    }
                });
        }
    }
};

// Retain one stripe of the symmetric operator per rank. A change in the
// globally agreed block list invalidates the history on every rank.
class OperatorMixing
{
    struct History
    {
        Base_Mixing::Broyden_Mixing mix{8, 1.};
        Base_Mixing::Mixing_Data data;
        Row input;
        std::vector<BlockOffsets> support;

        explicit History(const OperatorSlice& op) : input(op.values), support(op.spins)
        {
            const size_t bytes = checked_product(input.size(), sizeof(double));
            checked_product(bytes, mix.data_ndim);
            data.resize(mix.data_ndim, input.size(), sizeof(double));
            if (!data.data) throw std::bad_alloc();
        }

        bool matches(const OperatorSlice& op) const
        {
            if (support.size() != op.spins.size()) return false;
            for (size_t i = 0; i < support.size(); ++i)
            {
                const std::vector<AtomBlock>& blocks = support[i].blocks;
                const std::vector<AtomBlock>& next = op.spins[i].blocks;
                if (blocks.size() != next.size()) return false;
                for (size_t j = 0; j < blocks.size(); ++j)
                    if (blocks[j].a != next[j].a || blocks[j].b != next[j].b) return false;
            }
            return true;
        }
    };

    std::unique_ptr<History> history;
    bool extrapolated = false;
    bool confirm = false;

  public:
    // The final outer step must use the physical operator.
    bool require_physical(bool converged, int step, int limit)
    {
        confirm = (extrapolated && converged) || step + 1 == limit;
        return extrapolated;
    }

    void update(OperatorSlice& op, std::vector<SpinBlocks>& out, MPI_Comm comm)
    {
        extrapolated = false;
        if (confirm)
        {
            history.reset();
            confirm = false;
            return;
        }
        if (!history || !history->matches(op))
        {
            // The base mixer's history offsets are signed 32-bit integers.
            double oversized = op.values.size() > INT_MAX / 9;
            sum_matrix(&oversized, 1, comm);
            if (oversized) throw std::overflow_error("RI-RS operator stripe exceeds mixing index range");
            history.reset(new History(op));
            return;
        }
        History& h = *history;
        Base_Mixing::Mixing& mix = h.mix;
        mix.push_data(h.data, h.input.data(), op.values.data(), nullptr, true);
        mix.cal_coef(h.data, [&](double* a, double* b) { return op.inner_product(a, b, comm); });
        mix.mix_data(h.data, op.values.data());
        h.input = op.values;
        op.distribute(out, comm);
        extrapolated = true;
    }
};
} // namespace linear
} // namespace rirs
#endif
