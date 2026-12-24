#ifndef ABACUS_RIRS_FOURIER_H
#define ABACUS_RIRS_FOURIER_H
#include "raw_kernel.h"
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

template<class CV,class Cell>
Row transfer_fourier(CV& cv,const Cell& cell,const Row* adjoint,bool strain,
                  const Point& transfer, RadialTable& table)
{
    GPU gpu;
    const Geometry g(cell,cv);
    const int width=g.aux.back();
    const int p=dimension(size_t(2)*width);
    const size_t nf=size_t(3)*cell.nat;
    Row gradient(nf+(strain?9:0));
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis=cv.raw_basis(false);
    const size_t count=size_t(p)*p;
    Row V(adjoint?0:count);
    Points centers;
    for(int a=0;a<cell.nat;++a)
    {
        Point c=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        centers.push_back(c);
    }
    const bool half=false;
    const GammaWaves waves=table.sample(basis,g.lattice,transfer,half);
    const Points& dirs=waves.vectors;
    const GammaProjector pack(waves,table.radial,cell.omega,table.split,strain,half,basis);
    const int channels=pack.harmonics.size();
    bool first=true;
    if(adjoint) gpu.load_left(*adjoint);
    for(size_t start=0;start<dirs.size();start+=2048)
    {
        const int n=std::min<size_t>(2048,dirs.size()-start);
        Row chi(size_t(p)*2*n);
        Points dq(strain?chi.size():0);
        #pragma omp parallel
        {
            Row packet(pack.stride());
            #pragma omp for
            for(int k=0;k<n;++k)
            {
                const size_t index=start+k;
                pack(packet.data(),index);
                const Point& d=dirs[index];
                for (int a=0;a<cell.nat;++a)
                {
                    const double phase=-(d*centers[a]);
                    const int first_channel=pack.initial[g.type[a]];
                    int last_l=-1;
                    double c=0.;
                    double sn=0.;
                    for (int b=g.aux[a];b<g.aux[a+1];++b)
                    {
                        const int f=first_channel+b-g.aux[a];
                        const int l=pack.harmonics[f].l;
                        if (l!=last_l)
                        {
                            const double angle=phase-M_PI*l/2;
                            c=std::cos(angle);
                            sn=std::sin(angle);
                            last_l=l;
                        }
                        const size_t pos=b+size_t(2)*p*k;
                        const double value=packet[3+f];
                        chi[pos]=value*c;
                        chi[pos+p]=value*sn;
                        conjugate_column(&chi[pos],width);
                        if (strain)
                        {
                            const Point derivative(packet[3+f+channels],packet[3+f+2*channels],
                                                   packet[3+f+3*channels]);
                            dq[pos]=derivative*c;
                            dq[pos+p]=derivative*sn;
                            conjugate_column(&dq[pos],width);
                        }
                    }
                }
            }
        }
        if(adjoint)
        {
            Row back=gpu.apply_left(p,2*n,chi);
            #pragma omp parallel for
            for(int a=0;a<cell.nat;++a)
            {
                Point change;
                for(int k=0;k<n;++k)
                {
                    double phase=0;
                    for(int i=g.aux[a];i<g.aux[a+1];++i)
                    {
                        size_t j=i+size_t(2)*p*k;
                        phase+=back[j]*chi[j+p]-back[j+p]*chi[j];
                        j+=width;
                        phase+=back[j]*chi[j+p]-back[j+p]*chi[j];
                    }
                    change+=2*phase*dirs[start+k];
                }
                gradient[size_t(3)*a]+=change.x;
                gradient[size_t(3)*a+1]+=change.y;
                gradient[size_t(3)*a+2]+=change.z;
            }
            if(strain)
            {
                #pragma omp parallel
                {
                    double response[9]={};
                    #pragma omp for
                    for(int k=0;k<n;++k)
                    {
                        Point change;
                        double volume=0;
                        for(size_t j=size_t(2)*p*k;j<size_t(2)*p*(k+1);++j)
                        {
                            change+=back[j]*dq[j];
                            volume+=back[j]*chi[j];
                        }
                        add_reciprocal_strain(response,dirs[start+k],change,volume);
                        if (!table.split.omega && !dirs[start+k].norm2())
                            for (int i=0;i<9;++i)
                                response[i]+=volume*table.split.zero.strain[i]/table.split.zero.value;
                    }
                    #pragma omp critical
                    for(int i=0;i<9;++i) gradient[nf+i]+=response[i];
                }
            }
        }
        else
        {
            gpu.accumulate_outer(p,2*n,chi,first);
            first=false;
        }
    }
    if(adjoint) return gradient;
    if(!first) gpu.download(V);
    return V;
}

} // namespace rirs
#endif
