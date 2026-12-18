#include "mymath.h"

#include "timer.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace ModuleBase
{

void heapAjust(double *r, int *ind, int s, int m)
{
    int j = 0, ic = 0;
    double rc = 0.0;
    rc = r[s];
    ic = ind[s];

    for (j = 2 * s; j <= m; j *= 2)
    {
        if (j < m && (r[j] < r[j + 1]))
            j++;

        if (!(rc < r[j]))
            break;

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
    ModuleBase::timer::start("mymath", "heapsort");
    int i = 0, ic = 0;
    double rc = 0.0;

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
    ModuleBase::timer::end("mymath", "heapsort");
    return;
}

// Sort ra[0..n-1] in ascending order while carrying ind[0..n-1] along.
// Equal keys in ra are ordered by ascending ind.
// If ind[0] == 0 on entry, ind is initialized to 1..n before sorting.
void hpsort(int n, double *ra, int *ind)
{
    if (n <= 0)
    {
        return;
    }

    if (ind[0] == 0)
    {
        for (int i = 0; i < n; ++i)
        {
            ind[i] = i + 1;
        }
    }

    if (n < 2)
    {
        return;
    }

    const std::size_t count = static_cast<std::size_t>(n);
    std::vector<std::pair<double, int>> entries(count);
    for (std::size_t i = 0; i < count; ++i)
    {
        entries[i] = std::make_pair(ra[i], ind[i]);
    }

    std::sort(entries.begin(), entries.end());

    for (std::size_t i = 0; i < count; ++i)
    {
        ra[i] = entries[i].first;
        ind[i] = entries[i].second;
    }
}

} // namespace ModuleBase
