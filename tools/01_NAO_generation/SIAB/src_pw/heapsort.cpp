#include "heapsort.h"

#include "../src_spillage/common.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

// Sort 0-based arrays r[0..n-1] in ascending order while carrying ind[0..n-1] along.
// Equal values in r are ordered by ascending ind.
// If ind[0] == 0 on entry, ind[0..n-1] is initialized to 0..n-1 before sorting.
void heapsort(const int n, double *r, int *ind)
{
    timer::tick("mymath", "heapsort");
    if (n > 0)
    {
        if (ind[0] == 0)
        {
            for (int i = 0; i < n; ++i)
            {
                ind[i] = i;
            }
        }
        if (n >= 2)
        {
            const std::size_t count = static_cast<std::size_t>(n);
            std::vector<std::pair<double, int>> indexed_values(count);
            for (std::size_t i = 0; i < count; ++i)
            {
                indexed_values[i] = std::make_pair(r[i], ind[i]);
            }
            std::sort(indexed_values.begin(), indexed_values.end());
            for (std::size_t i = 0; i < count; ++i)
            {
                r[i] = indexed_values[i].first;
                ind[i] = indexed_values[i].second;
            }
        }
    }
    timer::tick("mymath", "heapsort");
}

// Sort 1-based arrays ra[1..n] in ascending order while carrying ind[1..n] along.
// Equal keys in ra are ordered by ascending ind.
// If ind[1] == 0 on entry, ind[1..n] is initialized to 1..n before sorting.
void hpsort(int n, double *ra, int *ind)
{
    if (n <= 0)
    {
        return;
    }

    if (ind[1] == 0)
    {
        for (int i = 1; i <= n; ++i)
        {
            ind[i] = i;
        }
    }

    if (n < 2)
    {
        return;
    }

    const std::size_t count = static_cast<std::size_t>(n);
    std::vector<std::pair<double, int>> entries(count);
    for (int i = 1; i <= n; ++i)
    {
        const std::size_t pos = static_cast<std::size_t>(i - 1);
        entries[pos] = std::make_pair(ra[i], ind[i]);
    }

    std::sort(entries.begin(), entries.end());

    for (int i = 1; i <= n; ++i)
    {
        const std::size_t pos = static_cast<std::size_t>(i - 1);
        ra[i] = entries[pos].first;
        ind[i] = entries[pos].second;
    }
}
