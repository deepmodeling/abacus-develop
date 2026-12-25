#ifndef ABACUS_RIRS_DERIVATIVE_H
#define ABACUS_RIRS_DERIVATIVE_H

#include "matrix_collective.h"
#include "adaptive.h"
#include "fine.h"
#include "orbital_gradient.h"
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
    const size_t nf = size_t(3) * cell.nat;
    const double spin_factor = k.densities.size() == 1 ? -2. : -1.;
    Row sum(nf + (k.strain ? 9 : 0));
    if (k.linear)
    {
        for (size_t s = 0; s < k.densities.size(); ++s)
        {
            k.linear->differentiate_spin(s, cv, cell, k.points, k.densities[s],
                                         k.strain, k.radial, k.comm, spin_factor, sum);
        }
    }
    else
    {
        for (const Row& d : k.densities)
        {
            IonicBars bars;
            adaptive(k,gpu,d,nullptr,&bars);
            gpu.clear();

            Row forces(sum.size());
            Row rhs;
            k.integrate(bars.xd,rhs,true,&forces);
            Row().swap(bars.xd);
            sampling_gradient(k,cell,g,basis,cutoff,bars.x,forces);
            Row().swap(bars.x);
            // Reciprocal derivatives enter with the opposite sign to the real-space forces.
            Row metric(bars.metric.capacity);
            distributed::download(metric.data(),bars.metric.data,metric.size());
            bars.metric.clear();
            const distributed::ProcessGrid shape=k.grid();
            const Row dv=distributed_fourier(cv,cell,shape,&metric,k.strain,k.radial);
            for (size_t i = 0; i < sum.size(); ++i)
                sum[i] += spin_factor * (forces[i] - dv[i]);
        }
    }
    sum_matrix(sum.data(),sum.size(),k.comm);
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
