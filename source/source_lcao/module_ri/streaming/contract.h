#pragma once
#include "gpu.h"
#include <mpi.h>
#include <fstream>

namespace rirs
{
struct Block
{
    Row phi, z;
    int n=0;
};

inline long long writes()
{
    std::ifstream io("/proc/self/io");
    std::string name;
    long long value;
    while (io >> name >> value)
        if (name == "write_bytes:") return value;
    throw std::runtime_error("no process I/O accounting");
}

template<class F> void real_only(std::true_type, F f) { f(0.); }
template<class F> void real_only(std::false_type, F) {}

template<class CV, class Cell, class Orbitals, class Density>
void screen(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
            const Density& density, MPI_Comm comm, double native)
{
    int rank, size;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    const auto start=writes();
    int la=0;
    for (const auto& t : basis) la=std::max(la,int(t.size())-1);
    Geometry g(cell,cv,6*cutoff);
    const int m=g.ao.back();
    Row d(m*m);
    for (const auto& left : density)
        for (const auto& right : left.second)
        {
            int a=left.first,b=right.first.first;
            for (int i=0;i<g.width(a);++i)
                for (int j=0;j<g.width(b);++j)
                    d[g.ao[a]+i+m*(g.ao[b]+j)]+=right.second(i,j);
        }
    MPI_Allreduce(MPI_IN_PLACE,d.data(),m*m,MPI_DOUBLE,MPI_SUM,comm);
    GPU gpu;
    const int nat=cell.nat;
    std::vector<std::vector<Block>> grids(3,std::vector<Block>(nat));
    auto offset=[&](Image x){return g.ao[x.first];};
    std::vector<std::vector<Image>> sphere(nat);
    std::vector<std::vector<Points>> pools(3,std::vector<Points>(nat));
    for (int a=rank;a<nat;a+=size)
        for (int s=0;s<3;++s)
            pools[s][a]=g.grid(a,6+2*s,la,lp,cutoff,basis);
    static_assert(sizeof(Point)==3*sizeof(double),"packed points");
    for (auto& pool : pools)
        for (int a=0;a<nat;++a)
        {
            int n=pool[a].size();
            MPI_Bcast(&n,1,MPI_INT,a%size,comm);
            pool[a].resize(n);
            MPI_Bcast(pool[a].data(),3*n,MPI_DOUBLE,a%size,comm);
        }
    for (int a=rank;a<nat;a+=size)
    {
        Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        for (size_t j=0;j<g.images.size();++j)
            if ((g.centers[j]-center).norm()<=2*cutoff) sphere[a].push_back(g.images[j]);
        int p=g.naux(a),w=g.width(a);
        Row folded(size_t(w)*m*p);
        stream(cv,cell,a,sphere[a],offset,[&](int,int ni,int j,int nj,const double* c,int nq) {
            if (nq!=p || ni!=w) throw std::runtime_error("RI dimension mismatch");
            for (int q=0;q<p;++q)
                for (int i=0;i<ni;++i)
                    for (int k=0;k<nj;++k)
                        folded[j+k+m*(i+w*q)] += 2* *c++;
        });
        for (int s=0;s<3;++s)
        {
            auto& block=grids[s][a];
            Points pts=pools[s][a];
            if (std::getenv("ABACUS_RIRS_EXTEND"))
                for (int b=0;b<nat;++b)
                {
                    if (a==b) continue;
                    for (Point pt : pools[s][b])
                    {
                        Point x=pt-center;
                        for (auto axis : {std::make_pair(&x.x,cell.latvec.e11),
                                          std::make_pair(&x.y,cell.latvec.e22),
                                          std::make_pair(&x.z,cell.latvec.e33)})
                            *axis.first=std::remainder(*axis.first,axis.second*cell.lat0);
                        if (x.norm()<3./0.529177210903) pts.push_back(center+x);
                    }
                }
            block.n=pts.size();
            block.phi=g.samples(pts,cutoff,basis);
            Fit fit(block.n,p,block.phi);
            fit.project(g.ao[a],w,gpu.multiply(block.n,w*p,m,block.phi,folded));
            block.z=std::move(fit).solve();
        }
    }
    for (int s=0;s<3;++s)
    {
        for (int a=0;a<nat;++a)
        {
            auto& block=grids[s][a];
            MPI_Bcast(&block.n,1,MPI_INT,a%size,comm);
            block.phi.resize(block.n*m);
            block.z.resize(block.n*g.naux(a));
            for (Row* r : {&block.phi,&block.z})
                MPI_Bcast(r->data(),r->size(),MPI_DOUBLE,a%size,comm);
        }
    }
    double sums[6]={};
    for (int a=rank;a<nat;a+=size)
    {
        int p=g.naux(a),w=g.width(a);
        // One directed center at a time. Gamma folds all translations.
        Row folded(size_t(w)*m*p);
        stream(cv,cell,a,sphere[a],offset,[&](int,int ni,int j,int nj,const double* c,int) {
            for (int q=0;q<p;++q)
                for (int i=0;i<ni;++i)
                    for (int k=0;k<nj;++k)
                        folded[j+k+m*(i+w*q)] += 2* *c++;
        });
        std::vector<Row> v(nat);
        for (int b=0;b<nat;++b) v[b].resize(p*g.naux(b));
        auto vs=cv.cal_Vs(cell,{a},g.images,{{"writable_Vws",false}});
        for (const auto& entry : vs[a])
        {
            int b=entry.first.first;
            for (int q=0;q<g.naux(b);++q)
                for (int i=0;i<p;++i) v[b][i+p*q]+=entry.second(i,q);
        }
        for (int s=0;s<3;++s)
        {
            auto& left=grids[s][a];
            for (int b=0;b<nat;++b)
            {
                const auto& right=grids[s][b];
                int n=right.n;
                Row y=gpu.multiply(n,m,m,right.phi,d);
                Row vz=gpu.multiply(p,n,g.naux(b),v[b],right.z,true);
                Row kernel=gpu.multiply(left.n,n,p,left.z,vz);
                Row rho=gpu.multiply(left.n,n,m,left.phi,y,true);
                for (size_t i=0;i<rho.size();++i) sums[2*s+1]+=kernel[i]*rho[i]*rho[i];
                Row cy=gpu.multiply(n,w*p,m,y,folded);
                for (int q=0;q<p;++q)
                    for (int i=0;i<w;++i)
                        for (int l=0;l<n;++l)
                            sums[2*s]+=cy[l+n*(i+w*q)]*y[l+n*(g.ao[a]+i)]*vz[q+p*l];
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,sums,6,MPI_DOUBLE,MPI_SUM,comm);
    long long bytes=writes()-start;
    MPI_Allreduce(MPI_IN_PLACE,&bytes,1,MPI_LONG_LONG,MPI_SUM,comm);
    if (!rank) std::printf("RIRS write_bytes=%lld\n",bytes);
    if (!rank)
        for (int s=0;s<3;++s)
            std::printf("RIRS alpha=%d native_Ry=%.15g cross_Ry=%.15g bilateral_Ry=%.15g\n",
                        6+2*s,native,-2*sums[2*s],-2*sums[2*s+1]);
}
} // namespace rirs
