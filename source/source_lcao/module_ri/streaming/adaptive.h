#ifndef ABACUS_RIRS_ADAPTIVE_H
#define ABACUS_RIRS_ADAPTIVE_H
#include "kernel.h"
#include "distributed_fit.h"
#include "matrix_collective.h"
namespace rirs {
// Return F=tr(Z^T G Z V^-1) and half its derivative before spin and sign.
struct IonicBars
{
    Row x;
    Row xd;
    Buffer metric;
};
inline double adaptive(Kernel& k, GPU& gpu, const Row& d, Row* gradient, IonicBars* bars)
{
    const int rank = k.rank;
    const int local = k.rows.size();
    const int m = k.ao.back();
    const int n = k.points.size();
    const int p = k.metric_width;
    Row xd = gpu.multiply(local, m, m, k.x, d);
    gpu.clear();
    Row y(size_t(local) * p);
    k.integrate(xd, y, false, nullptr);
    Row u;
    double energy;
    {
        const distributed::ProcessGrid shape = k.grid();
        distributed::Grid grid(shape);
        Row* output = gradient || bars ? &u : nullptr;
        Buffer* dv = bars ? &bars->metric : nullptr;
        energy = distributed::fit(grid, n, m, p, k.kernel, k.x, xd, y, output, dv);
    }
    if (!gradient && !bars) return energy;
    Row back(k.x.size());
    k.integrate(xd, back, true, nullptr);
    if (bars)
    {
        Row copy;
        if (gradient) copy = u;
        Row& dx = gradient ? copy : u;
        for (size_t i = 0; i < dx.size(); ++i) dx[i] = 4 * (dx[i] + back[i]);
        if (!gradient) Row().swap(back);
        bars->x = gpu.multiply(local, m, m, dx, d);
        bars->xd = std::move(xd);
    }
    if (gradient)
    {
        for (size_t i = 0; i < u.size(); ++i) u[i] += 2 * back[i];
        *gradient = gpu.multiply(m, m, local, k.x, u, false, true);
        sum_matrix(gradient->data(), gradient->size(), k.comm);
    }
    std::printf("BLOCK_FIT,%d,%d,%d,%d,%d,%.16g\n",rank,n,m,p,local,energy);
    return energy;
}
} // namespace rirs
#endif
