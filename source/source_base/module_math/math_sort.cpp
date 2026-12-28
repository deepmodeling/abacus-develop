#include "math_sort.h"

#include "source_base/timer.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace ModuleBase
{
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
    ModuleBase::timer::start("math_sort", "heapsort");
    if (n <= 0)
    {
        ModuleBase::timer::end("math_sort", "heapsort");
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
    ModuleBase::timer::end("math_sort", "heapsort");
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
