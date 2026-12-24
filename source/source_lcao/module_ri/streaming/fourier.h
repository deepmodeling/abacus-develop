#ifndef ABACUS_RIRS_FOURIER_H
#define ABACUS_RIRS_FOURIER_H
#include "sample.h"
#include "gamma_waves.h"
#include <type_traits>
#include "fourier_blocks.h"
namespace rirs
{
struct RadialTable
{
    RangeSplit split;
    ReciprocalSphere sphere;
    GammaRadials radial;

    template<class Basis>
    GammaWaves sample(const Basis& basis,const ModuleBase::Matrix3& lattice,const Point& shift,bool half)
    {
        GammaWaves waves=sphere.enumerate(lattice,shift,half);
        double max_square=0.;
        for (const Point& q:waves.vectors)
        {
            const double square=q.norm2();
            max_square=std::max(square,max_square);
        }
        const double maximum=std::sqrt(max_square);
        radial.build(basis,maximum);
        return waves;
    }
};

template<class CV,class Cell>
Row distributed_fourier(CV& cv,const Cell& cell,const distributed::ProcessGrid& shape,const Row* adjoint,
                        bool strain,RadialTable& table)
{
    Geometry g(cell,cv);
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis=cv.raw_basis(false);
    const Point origin;
    const GammaWaves waves=table.sample(basis,g.lattice,origin,true);
    const GammaProjector pack(waves,table.radial,cell.omega,table.split,strain,true,basis);
    for (int a=0;a<cell.nat;++a)
    {
        g.images.push_back({a,{0,0,0}});
        const Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        g.centers.push_back(center);
    }
    Row projection=distributed::fourier_blocks(g,g.centers,pack,shape,adjoint);
    if (strain && adjoint && !table.split.omega)
    {
        // The projection already differentiated 1/volume. Only the
        // derivative of the Madelung coefficient remains at G=0.
        const int p=g.aux.back();
        const int rows=distributed::local_count(p,shape.ir,shape.nr,shape.block);
        const int cols=distributed::local_count(p,shape.ic,shape.nc,shape.block);
        Row monopoles(p);
        Row packet(pack.stride());
        pack(packet.data(),0);
        for (int a=0;a<cell.nat;++a)
        {
            const double* first=packet.data()+3+pack.initial[g.type[a]];
            std::copy_n(first,g.naux(a),monopoles.data()+g.aux[a]);
        }
        double weight=0.;
        for (int j=0;j<cols;++j)
        {
            const int col=shape.global(j,shape.ic,shape.nc);
            if (!monopoles[col]) continue;
            for (int i=0;i<rows;++i)
            {
                const int row=shape.global(i,shape.ir,shape.nr);
                weight+=(*adjoint)[i+size_t(rows)*j]*monopoles[row]*monopoles[col];
            }
        }
        const size_t nf=size_t(3)*cell.nat;
        for (int i=0;i<9;++i)
            projection[nf+i]+=weight*table.split.zero.strain[i]/table.split.zero.value;
    }
    return projection;
}

// A nonzero transfer samples the full shifted sphere. Only q=0
// contains the Madelung mode and can use the Gamma half sphere.
template<class T,class CV,class Cell>
Row shifted_metric(CV& cv,const Cell& cell,const distributed::ProcessGrid& grid,const Point& transfer,
                   RadialTable& table,const std::vector<T>* adjoint,bool strain,std::vector<T>& metric)
{
    Geometry g(cell,cv);
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis=cv.raw_basis(false);
    const GammaWaves waves=table.sample(basis,g.lattice,transfer,false);
    if (waves.vectors.empty()) throw std::invalid_argument("empty Bloch reciprocal sphere");
    const GammaProjector pack(waves,table.radial,cell.omega,table.split,strain,false,basis);
    for (int a=0; a<cell.nat; ++a)
    {
        g.images.push_back({a,{0,0,0}});
        const Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        g.centers.push_back(center);
    }
    return distributed::transfer_blocks(g,g.centers,pack,grid,adjoint,transfer,metric);
}

template<class CV,class Cell>
Row shifted_metric(CV& cv,const Cell& cell,const distributed::ProcessGrid& grid,const Point& transfer,
                   RadialTable& table,const Row* adjoint,bool strain,Row& metric)
{
    if (transfer.norm2())
        return shifted_metric<double>(cv,cell,grid,transfer,table,adjoint,strain,metric);
    if (adjoint) return distributed_fourier(cv,cell,grid,adjoint,strain,table);
    metric=distributed_fourier(cv,cell,grid,nullptr,false,table);
    return Row();
}
}
#endif
