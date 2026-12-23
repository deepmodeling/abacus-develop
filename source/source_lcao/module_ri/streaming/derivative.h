#ifndef ABACUS_RIRS_DERIVATIVE_H
#define ABACUS_RIRS_DERIVATIVE_H

#include "adaptive.h"
#include "fine.h"
#include "fourier.h"
#include "source_base/parallel_device.h"

namespace rirs
{
template<class CV, class Cell, class Basis, class Ex>
void differentiate(Kernel& k, CV& cv, const Cell& cell, const Basis& basis, double cutoff, Ex& ex)
{
    if (k.differentiated) return;
    const long long before = writes();
    const double tic = barrier(k.comm);
    Geometry g(cell,cv,60.);
    GPU gpu;
    const int n = k.points.size();
    const int alpha = n / g.ao.back();
    const int nf = 3 * cell.nat;
    const double spin_factor = k.densities.size() == 1 ? -2. : -1.;
    Row sum(nf + (k.strain ? 9 : 0));
    for (const Row& d : k.densities)
    {
        IonicBars bars;
        adaptive(k,gpu,d,nullptr,&bars);
        gpu.clear();

        Row forces(sum.size());
        Row rhs;
        fine_rhs(basis,cv.raw_basis(true),g,bars.xd,n,k.rank,k.ranks,rhs,nullptr,true,&forces);
        Row().swap(bars.xd);
        for (int a = k.rank; a < cell.nat; a += k.ranks)
        {
            const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
            for (size_t j = 0; j < g.images.size(); ++j)
            {
                const int b = g.images[j].first;
                Point grad;
                for (int i = alpha*g.ao[a]; i < alpha*g.ao[a+1]; ++i)
                {
                    const Point delta = k.points[i] - g.centers[j];
                    if (delta.norm() < cutoff)
                    {
                        double* bar = bars.x.data() + i + n*g.ao[b];
                        evaluate(basis[g.type[b]],delta,bar,n,&grad);
                    }
                }
                const Point separation = g.centers[j] - center;
                add_image_force(forces,cell.nat,a,b,separation,grad);
            }
        }
        Row().swap(bars.x);
        if (k.shared_fit)
        {
            bars.v.resize(size_t(k.metric_width)*k.metric_width);
            Parallel_Common::bcast_data(bars.v.data(),bars.v.size(),k.comm);
        }
        // The real-space accumulators contain forces. The reciprocal
        // contraction returns energy derivatives, hence the minus sign.
        const Row dv = fourier(cv,cell,k.rank,k.ranks,&bars.v,k.strain);
        for (size_t i = 0; i < sum.size(); ++i)
            sum[i] += spin_factor * (forces[i] - dv[i]);
    }
    Parallel_Common::reduce_data(sum.data(),sum.size(),k.comm);
    ex.force_exx.create(cell.nat,3);
    std::copy_n(sum.begin(),nf,ex.force_exx.c);
    if (k.strain)
    {
        ex.stress_exx.create(3,3);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                ex.stress_exx(i,j) = (sum[nf+3*i+j] + sum[nf+3*j+i]) / (2*cell.omega);
    }
    k.differentiated = true;
    const double elapsed = barrier(k.comm) - tic;
    const long long bytes = writes() - before;
    std::printf("RIRS_IO,force,%d,%.9g,%lld\n",k.rank,elapsed,bytes);
}
} // namespace rirs
#endif
