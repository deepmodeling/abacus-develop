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
    release_ks_solver();
    const Basis& auxiliary=k.screened(cv);
    const Geometry g(cell,cv,basis,auxiliary,k.tail_width);
    GPU gpu;
    const int n = k.points.size();
    const int alpha = n / g.ao.back();
    const int nf = 3 * cell.nat;
    const double spin_factor = k.densities.size() == 1 ? -2. : -1.;
    Row sum(nf + (k.strain ? 9 : 0));
    const bool blocked=k.blocked;
    const int local=blocked ? int(k.rows.size()) : n;
    const int first=blocked ? 0 : k.rank;
    const int stride=blocked ? 1 : k.ranks;
    std::vector<int> positions(n,-1);
    for (int i=0;i<local;++i)
    {
        const int row=blocked ? k.rows[i] : i;
        positions[row]=i;
    }
    for (const Row& d : k.densities)
    {
        IonicBars bars;
        adaptive(k,gpu,d,nullptr,&bars);
        gpu.clear();

        Row forces(sum.size());
        Row rhs;
        k.integrate(bars.xd,rhs,true,&forces);
        Row().swap(bars.xd);
        for (int a = first; a < cell.nat; a += stride)
        {
            const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
            for (size_t j = 0; j < g.images.size(); ++j)
            {
                const int b = g.images[j].first;
                Point grad;
                for (int i = alpha*g.ao[a]; i < alpha*g.ao[a+1]; ++i)
                {
                    if (positions[i]<0) continue;
                    const Point delta = k.points[i] - g.centers[j];
                    if (delta.norm() < cutoff)
                    {
                        double* bar = bars.x.data() + positions[i] + size_t(local)*g.ao[b];
                        evaluate(basis[g.type[b]],delta,bar,local,&grad);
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
        Row dv;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (blocked)
        {
            bars.v.resize(bars.metric.capacity);
            distributed::download(bars.v.data(),bars.metric.data,bars.v.size());
            bars.metric.clear();
            dv=distributed_fourier(cv,cell,k.rank,k.ranks,&bars.v,k.strain,k.radial);
        }
        else
#endif
        dv = fourier(cv,cell,k.rank,k.ranks,&bars.v,k.strain,k.radial);
        for (size_t i = 0; i < sum.size(); ++i)
            sum[i] += spin_factor * (forces[i] - dv[i]);
    }
    Parallel_Common::reduce_data(sum.data(),sum.size(),k.comm);
    ex.force_exx.create(cell.nat,3);
    std::copy_n(sum.begin(),nf,ex.force_exx.c);
    if (k.strain)
    {
        double* raw=sum.data()+nf;
        const double scale=1./cell.omega;
        exchange_stress(ex,raw,scale,k.rank);
    }
    k.differentiated = true;
    const double elapsed = barrier(k.comm) - tic;
    const long long bytes = writes() - before;
    std::printf("RIRS_IO,force,%d,%.9g,%lld\n",k.rank,elapsed,bytes);
}
} // namespace rirs
#endif
