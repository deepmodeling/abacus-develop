#include "source_lcao/module_ri/streaming/sample_rows.h"
#include <cassert>
#include <numeric>

int main()
{
    using namespace rirs;
    const size_t gib = size_t(1) << 30;
    assert(sample_batch_count(4480, 5952, 36032, 12 * gib) == 1);
    assert(sample_batch_count(7040, 9300, 56300, 12 * gib) == 1);
    assert(sample_batch_count(7040, 9300, 56300, 6 * gib) == 2);
    assert(sample_batch_count(0, 9300, 56300, 0) == 0);
    for (const int local : {0, 1, 257, 513})
    {
        const int batches = std::min(4, local);
        std::vector<int> rows(local);
        std::iota(rows.rbegin(), rows.rend(), 17);
        for (const bool reverse : {false, true})
        {
            const int inputs = reverse ? 10 : 3;
            const int outputs = reverse ? 3 : 7;
            Row xd(size_t(inputs) * local);
            Row integral(size_t(outputs) * local);
            for (int j = 0; j < inputs; ++j)
            {
                for (int i = 0; i < local; ++i) xd[i + local * j] = rows[i] + j * 1000;
            }
            int count = 0;
            sample_in_batches(xd, rows, integral, batches,
                [&](const Row& x, const std::vector<int>& ids, Row& y) {
                    ++count;
                    const size_t length = ids.size();
                    for (int j = 0; j < inputs; ++j)
                    {
                        for (size_t i = 0; i < length; ++i)
                        {
                            assert(x[i + j * length] == ids[i] + 1000 * j);
                        }
                    }
                    for (int j = 0; j < outputs; ++j)
                    {
                        for (size_t i = 0; i < length; ++i)
                        {
                            y[i + j * length] += x[i + (inputs - 1) * length] + 10000 * j;
                        }
                    }
                });
            assert(count == batches);
            for (int j = 0; j < outputs; ++j)
            {
                for (int i = 0; i < local; ++i)
                {
                    assert(integral[i + j * local] == rows[i] + 1000 * (inputs - 1) + 10000 * j);
                }
            }
        }
    }
}
