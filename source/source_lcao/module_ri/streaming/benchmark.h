#pragma once
#include "sweep.h"
#include "exchange.h"

namespace rirs
{
struct Tile
{
    std::vector<int> index;
    Row z, vz, folded;
};

inline double barrier(MPI_Comm comm)
{
    MPI_Barrier(comm);
    return MPI_Wtime();
}

struct Kernel
{
    const UnitCell* cell=nullptr;
    Row x,local,kernel;
    Points offsets,points;
    std::vector<Tile> tiles;
    std::vector<Row> densities;
    std::vector<int> ao;
    MPI_Comm comm;
    bool differentiated=false;
    bool dunlap=false;
};

template<class CV, class Cell, class Orbitals, class Density>
void benchmark(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
               const Density& density, MPI_Comm comm, Kernel* cache=nullptr)
{
    int rank,size,device;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    if (cudaGetDevice(&device)!=cudaSuccess) throw std::runtime_error("GPU unavailable");
    char pci[32]={};
    cudaDeviceGetPCIBusId(pci,sizeof(pci),device);
    const auto io=writes();
    const double start=barrier(comm);
    GPU gpu;
    Geometry g(cell,cv,6*cutoff);
    int la=0;
    for (const auto& t:basis) la=std::max(la,int(t.size())-1);
    const int nat=cell.nat,m=g.ao.back(),n=10*m;
    if (size!=4 || (nat!=135 && nat!=40 && nat!=5))
        throw std::invalid_argument("expected Gamma BTO on four ranks");
    Point periods=cell.lat0*Point(cell.latvec.e11,cell.latvec.e22,cell.latvec.e33);
    Geometry ideal=g;
    for (Point& pt:ideal.centers)
        for (double* coord:{&pt.x,&pt.y,&pt.z})
            *coord=std::round(*coord/3.775)*3.775;
    std::vector<Tile> tile(nat);
    Points pts(n);
    Points offsets(n);
    const bool reuse=cache && !cache->offsets.empty();
    if (reuse)
    {
        if (cache->ao!=g.ao) throw std::invalid_argument("changed orbital layout");
        offsets=std::move(cache->offsets);
        cache->tiles.clear();
        Row().swap(cache->x);
        Row().swap(cache->kernel);
        Row().swap(cache->local);
        cache->densities.clear();
    }
    Row x(size_t(n)*m);
    int owned=0;
    for (int a=rank;a<nat;a+=size)
    {
        const int first=10*g.ao[a],count=10*g.width(a);
        ++owned;
        auto atom=std::find(g.images.begin(),g.images.end(),Image{a,{0,0,0}})-g.images.begin();
        if (!reuse)
        {
            auto ref=ideal.grid(a,10,la,lp,cutoff,basis);
            for (int i=0;i<count;++i) offsets[first+i]=ref[i]-ideal.centers[atom];
        }
        Points p(count);
        for (int i=0;i<count;++i) p[i]=g.centers[atom]+offsets[first+i];
        std::copy(p.begin(),p.end(),pts.begin()+first);
        Row values=g.samples(p,cutoff,basis);
        for (int j=0;j<m;++j)
            std::copy_n(values.data()+count*j,count,x.data()+n*j+first);
    }
    for (int a=0;a<nat;++a)
        MPI_Bcast(pts.data()+10*g.ao[a],30*g.width(a),MPI_DOUBLE,a%size,comm);
    MPI_Allreduce(MPI_IN_PLACE,x.data(),x.size(),MPI_DOUBLE,MPI_SUM,comm);
    const double gridded=barrier(comm);
    int minpts=n,maxpts=0;
    {
    SphereFit solver;
    for (int a=0;a<nat;++a)
    {
        Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        auto& t=tile[a];
        for (int i=0;i<n;++i)
        {
            if (in_sphere(pts[i]-center,periods,13.))
                t.index.push_back(i);
        }
        if (a%size!=rank) continue;
        std::vector<Image> sphere;
        for (size_t j=0;j<g.images.size();++j)
            if ((g.centers[j]-center).norm()<=2*cutoff) sphere.push_back(g.images[j]);
        const int p=g.naux(a),w=g.width(a),r=t.index.size();
        minpts=std::min(minpts,r);
        maxpts=std::max(maxpts,r);
        Row folded(size_t(w)*m*p);
        stream(cv,cell,a,sphere,[&](Image b){return g.ao[b.first];},
               [&](int,int ni,int j,int nj,const double* c,int nq) {
            if (nq!=p || ni!=w) throw std::runtime_error("RI dimension mismatch");
            for (int q=0;q<p;++q)
                for (int i=0;i<ni;++i)
                    for (int k=0;k<nj;++k) folded[j+k+m*(i+w*q)]+=2* *c++;
        });
        Row phi(size_t(r)*m);
        for (int j=0;j<m;++j)
            for (int i=0;i<r;++i) phi[i+j*r]=x[t.index[i]+j*n];
        Row rhs=project(gpu,phi,folded,r,m,g.ao[a],w,p);
        if(cache && cache->dunlap) t.folded=std::move(folded);
        Row gram=gpu.multiply(r,r,m,phi,phi,true);
        std::vector<int> local_index(r);
        std::iota(local_index.begin(),local_index.end(),0);
        t.z=solver.solve(gram,rhs,local_index,r,p);
    }
    }
    for (int a=0;a<nat;++a)
    {
        auto& t=tile[a];
        t.z.resize(t.index.size()*g.naux(a));
        MPI_Bcast(t.z.data(),t.z.size(),MPI_DOUBLE,a%size,comm);
    }
    const double fitted=barrier(comm);
    for (int a=rank;a<nat;a+=size)
    {
        const int p=g.naux(a);
        auto& vz=tile[a].vz;
        vz.resize(size_t(p)*n);
        std::vector<Row> v(nat);
        for (int b=0;b<nat;++b) v[b].resize(p*g.naux(b));
        auto vs=cv.cal_Vs(cell,{a},g.images,{{"writable_Vws",false}});
        for (const auto& entry:vs[a])
        {
            int b=entry.first.first;
            for (int q=0;q<g.naux(b);++q)
                for (int i=0;i<p;++i) v[b][i+p*q]+=entry.second(i,q);
        }
        for (int b=0;b<nat;++b)
        {
            const auto& t=tile[b];
            Row part=gpu.multiply(p,t.index.size(),g.naux(b),v[b],t.z,true);
            for (size_t j=0;j<t.index.size();++j)
                for (int i=0;i<p;++i) vz[i+p*t.index[j]]+=part[i+p*j];
        }
    }
    const double projected=barrier(comm);
    const int begin=n*rank/size,width=n*(rank+1)/size-begin;
    Row kernel(size_t(n)*width);
    for (int owner=0;owner<size;++owner)
    {
        const int first=n*owner/size,end=n*(owner+1)/size;
        for (int j=first;j<end;j+=1024)
        {
            int cols=std::min(1024,end-j);
            Row slab(size_t(n)*cols);
            for (int a=rank;a<nat;a+=size)
            {
                const auto& t=tile[a];
                const int r=t.index.size(),p=g.naux(a);
                Row slice(t.vz.begin()+j*p,t.vz.begin()+(j+cols)*p);
                Row block=gpu.multiply(r,cols,p,t.z,slice);
                for (int l=0;l<cols;++l)
                    for (int i=0;i<r;++i) slab[t.index[i]+n*l]+=block[i+r*l];
            }
            MPI_Reduce(slab.data(),owner==rank?kernel.data()+n*(j-first):nullptr,
                       slab.size(),MPI_DOUBLE,MPI_SUM,owner,comm);
        }
    }
    if (!cache) tile.clear();
    Row local(size_t(width)*m);
    for (int i=0;i<width;++i)
        for (int j=0;j<m;++j) local[j+i*m]=x[begin+i+j*n];
    const double built=barrier(comm);
    const auto construction_io=writes();
    if (cache)
    {
        cache->comm=comm;
        cache->ao=g.ao;
        cache->offsets=std::move(offsets);
        cache->points=std::move(pts);
        cache->tiles=std::move(tile);
        cache->kernel=std::move(kernel);
        cache->local=std::move(local);
        cache->x=std::move(x);
        cache->differentiated=false;
        cache->densities.clear();
        std::printf("POLARON build rank=%d atoms=%d grid=%d support=%d,%d seconds=%.6f bytes=%lld reuse=%d pci=%s\n",
                    rank,owned,n,minpts,maxpts,built-start,construction_io-io,int(reuse),pci);
        return;
    }
    double seconds[3],energy[3],asymmetry=0;
    for (int step=0;step<3;++step)
    {
        const double before=barrier(comm);
        Row d(size_t(m)*m);
        for (const auto& left:density)
            for (const auto& right:left.second)
            {
                int a=left.first,b=right.first.first;
                for (int i=0;i<g.width(a);++i)
                    for (int j=0;j<g.width(b);++j)
                        d[g.ao[a]+i+m*(g.ao[b]+j)]+=right.second(i,j);
            }
        MPI_Allreduce(MPI_IN_PLACE,d.data(),d.size(),MPI_DOUBLE,MPI_SUM,comm);
        Row h=exchange(gpu,x,local,kernel,d,m,n,width);
        MPI_Allreduce(MPI_IN_PLACE,h.data(),h.size(),MPI_DOUBLE,MPI_SUM,comm);
        for (double& e:h) e*=-2;
        energy[step]=std::inner_product(h.begin(),h.end(),d.begin(),0.);
        seconds[step]=barrier(comm)-before;
        for (int i=0;i<m;++i)
            for (int j=0;j<i;++j) asymmetry=std::max(asymmetry,std::abs(h[i+j*m]-h[j+i*m]));
    }
    const auto finish_io=writes();
    std::printf("RIRS135 rank=%d pci=%s atoms=%d columns=%d:%d min=%d max=%d build_bytes=%lld steps_bytes=%lld\n",
                rank,pci,owned,begin,begin+width,minpts,maxpts,construction_io-io,finish_io-construction_io);
    if (!rank)
    {
        std::printf("RIRS135 ao=%d points=%d grid=%.6f fit=%.6f vz=%.6f assemble=%.6f total=%.6f asym=%.9g\n",
                    m,n,gridded-start,fitted-gridded,projected-fitted,built-projected,built-start,asymmetry);
        for (int i=0;i<3;++i)
            std::printf("RIRS135 step=%d seconds=%.6f raw_Ry=%.15g\n",i+1,seconds[i],energy[i]);
    }
    std::fflush(stdout);
}
} // namespace rirs
