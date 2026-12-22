#ifndef RIRS_WINDOWS_H
#define RIRS_WINDOWS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <vector>

using Index = std::array<int, 3>;

static Index wrap(Index k, const Index& bins)
{
    for (int j = 0; j < 3; ++j)
    {
        k[j] %= bins[j];
        if (k[j] < 0) k[j] += bins[j];
    }
    return k;
}

// Row lattice. Input positions are wrapped fractional coordinates.
// Sum over images before saturating the window to avoid minimum-image ties.
extern "C" void windows(int n, const double* f, const double* a, const double* inv,
                        double radius, double width, double* out)
{
    Index bins;
    Index reach;
    for (int j = 0; j < 3; ++j)
    {
        double norm2 = 0;
        for (int i = 0; i < 3; ++i) norm2 += inv[3*i+j]*inv[3*i+j];
        const double extent = radius * std::sqrt(norm2);
        const int count = 1 / (width * std::sqrt(norm2));
        bins[j] = std::max(1, count);
        reach[j] = std::ceil(extent * bins[j]);
    }
    std::map<Index, std::vector<int>> cells;
    std::vector<Index> key(n);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < 3; ++j) key[i][j] = std::floor(f[3*i+j]*bins[j]);
        cells[key[i]].push_back(i);
    }
    for (int i = 0; i < n; ++i)
    {
        for (int x = -reach[0]; x <= reach[0]; ++x)
        for (int y = -reach[1]; y <= reach[1]; ++y)
        for (int z = -reach[2]; z <= reach[2]; ++z)
        {
            const Index k = {{key[i][0]+x, key[i][1]+y, key[i][2]+z}};
            const Index b = wrap(k, bins);
            if (!cells.count(b)) continue;
            for (int j : cells.at(b))
            {
                double d[3] = {};
                for (int p = 0; p < 3; ++p)
                {
                    const double df = f[3*j+p]-f[3*i+p]+(k[p]-b[p])/bins[p];
                    for (int q = 0; q < 3; ++q) d[q] += df*a[3*p+q];
                }
                const double r2 = d[0]*d[0]+d[1]*d[1]+d[2]*d[2];
                if (r2 >= radius*radius) continue;
                double* w = out + 13*(i*n+j);
                const double r = std::sqrt(r2);
                if (r <= 0.7*radius)
                {
                    w[0] += 1;
                    continue;
                }
                const double t = (radius-r)/(0.3*radius);
                w[0] += t*t*t*(10+t*(-15+6*t));
                const double g = -30*t*t*(1-t)*(1-t)/(0.3*radius*r);
                for (int p = 0; p < 3; ++p)
                {
                    w[1+p] += g*d[p];
                    for (int q = 0; q < 3; ++q) w[4+3*p+q] += g*d[p]*d[q];
                }
            }
        }
    }
    for (int i = 0; i < n*n; ++i)
    {
        double* w = out + 13*i;
        const double t = std::min(1.0, w[0]);
        w[0] = t*t*t*(10+t*(-15+6*t));
        for (int j = 1; j < 13; ++j) w[j] *= 30*t*t*(1-t)*(1-t);
    }
}

#endif
