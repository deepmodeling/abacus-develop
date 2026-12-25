#ifndef ABACUS_TEST_LINEAR_FIXTURE_H
#define ABACUS_TEST_LINEAR_FIXTURE_H

#include "../ri_rs/linear_fock.h"

namespace
{
// Expand a column-major test matrix into the atom pairs owned by one rank.
rirs::linear::SpinBlocks spin_blocks(const std::vector<int>& ao, const rirs::Row& density)
{
    rirs::linear::SpinBlocks spin;
    for (size_t a = 0; a + 1 < ao.size(); ++a)
        for (size_t b = 0; b + 1 < ao.size(); ++b)
        {
            const size_t na = ao[a + 1] - ao[a];
            const size_t nb = ao[b + 1] - ao[b];
            RI::Tensor<double> block({na, nb});
            for (size_t i = 0; i < na; ++i)
                for (size_t j = 0; j < nb; ++j)
                    block(i, j) = density[ao[a] + i + ao.back() * (ao[b] + j)];
            spin[a][{int(b), {0, 0, 0}}] = std::move(block);
        }
    return spin;
}
} // namespace
#endif
