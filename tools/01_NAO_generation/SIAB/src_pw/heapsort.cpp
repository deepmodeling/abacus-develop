#include "heapsort.h"

#include "../src_spillage/common.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace
{

void heap_adjust(double *r, int *ind, int s, int m)
{
    double rc = r[s];
    int ic = ind[s];

    for (int j = 2 * s; j <= m; j *= 2)
    {
        if (j < m && (r[j] < r[j + 1]))
        {
            ++j;
        }

        if (!(rc < r[j]))
        {
            break;
        }

        r[s] = r[j];
        ind[s] = ind[j];
        s = j;
    }

    r[s] = rc;
    ind[s] = ic;
}

} // namespace

void heapsort(const int n, double *r, int *ind)
{
    timer::tick("heapsort", "heapsort");
    if (n <= 0)
    {
        timer::tick("heapsort", "heapsort");
        return;
    }

    if (ind[0] == 0)
    {
        for (int i = 0; i < n; ++i)
        {
            ind[i] = i;
        }
    }

    const int last = n - 1;
    for (int i = n / 2; i >= 0; --i)
    {
        heap_adjust(r, ind, i, last);
    }

    for (int i = n - 1; i > 0; --i)
    {
        const double rc = r[0];
        r[0] = r[i];
        r[i] = rc;
        const int ic = ind[0];
        ind[0] = ind[i];
        ind[i] = ic;
        const int prev = i - 1;
        heap_adjust(r, ind, 0, prev);
    }
    timer::tick("heapsort", "heapsort");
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
