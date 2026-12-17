#include "heapsort.h"

#include "../src_spillage/common.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

void heapAjust(
    double *r,
    int *ind,
    int s,
    int m)
{
    int j, ic;
    double rc;
    rc = r[s];
    ic = ind[s];

    for (j = 2 * s; j <= m; j *= 2)
    {
        if (j < m && (r[j] < r[j + 1]))
        {
            j++;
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
    return;
}

void heapsort(const int n, double *r, int *ind)
{
    timer::tick("mymath", "heapsort");
    int i, ic;
    double rc;

    if (ind[0] == 0)
    {
        for (i = 0; i < n; i++)
        {
            ind[i] = i;
        }
    }

    for (i = n / 2; i >= 0; i--)
    {
        heapAjust(r, ind, i, n - 1);
    }

    for (i = n - 1; i > 0; i--)
    {
        rc = r[0];
        r[0] = r[i];
        r[i] = rc;
        ic = ind[0];
        ind[0] = ind[i];
        ind[i] = ic;
        heapAjust(r, ind, 0, i - 1);
    }
    timer::tick("mymath", "heapsort");
    return;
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
