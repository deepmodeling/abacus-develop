#include "mymath.h"

#include "timer.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace ModuleBase
{

namespace
{

void sort_values_with_index(const int n, double *values, int *indices, const int index_base)
{
    if (n <= 0)
    {
        return;
    }

    if (indices[0] == 0)
    {
        for (int i = 0; i < n; ++i)
        {
            indices[i] = i + index_base;
        }
    }

    if (n < 2)
    {
        return;
    }

    const std::size_t count = static_cast<std::size_t>(n);
    std::vector<std::pair<double, int>> indexed_values(count);
    for (std::size_t i = 0; i < count; ++i)
    {
        indexed_values[i] = std::make_pair(values[i], indices[i]);
    }

    std::sort(indexed_values.begin(), indexed_values.end());

    for (std::size_t i = 0; i < count; ++i)
    {
        values[i] = indexed_values[i].first;
        indices[i] = indexed_values[i].second;
    }
}

} // namespace

// Sort r[0..n-1] in ascending order while carrying ind[0..n-1] along.
// Equal values in r are ordered by ascending ind.
// If ind[0] == 0 on entry, ind is initialized to 0..n-1 before sorting.
void heapsort(const int n, double *r, int *ind)
{
    ModuleBase::timer::start("mymath", "heapsort");
    sort_values_with_index(n, r, ind, 0);
    ModuleBase::timer::end("mymath", "heapsort");
}

// Sort ra[0..n-1] in ascending order while carrying ind[0..n-1] along.
// Equal values in ra are ordered by ascending ind.
// If ind[0] == 0 on entry, ind is initialized to 1..n before sorting.
void hpsort(int n, double *ra, int *ind)
{
    sort_values_with_index(n, ra, ind, 1);
}

} // namespace ModuleBase
