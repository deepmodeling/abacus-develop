#pragma once
#include "contract.h"
#include "sphere_fit.h"

namespace rirs
{
inline Row project(GPU& gpu, const Row& x, const Row& folded,
                   int n,int m,int offset,int w,int p)
{
    Row y=gpu.multiply(n,w*p,m,x,folded);
    Row result(n*p);
    #pragma omp parallel for
    for (int q=0;q<p;++q)
        for (int i=0;i<w;++i)
            for (int l=0;l<n;++l)
                result[l+q*n]+=x[l+(offset+i)*n]*y[l+(i+w*q)*n];
    return result;
}

template<class CV, class Cell, class Orbitals, class Density>
void sweep(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
           const Density& density, MPI_Comm comm, double native)
{
    int rank,size;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    auto stamp=[&](){ MPI_Barrier(comm); return MPI_Wtime(); };
    const auto start_io=writes();
    const double start=stamp();
    Geometry g(cell,cv,6*cutoff);
    const int nat=cell.nat,m=g.ao.back(),n=10*m,aux=g.aux.back();
    if (nat!=40 || size!=4) throw std::invalid_argument("expected BTO40 on four ranks");
    int la=0;
    for (const auto& t:basis) la=std::max(la,int(t.size())-1);
    GPU gpu;
    SphereFit solver;
    Points center;
    for (int a=0;a<nat;++a) center.push_back(cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]]);
    Point periods=cell.lat0*Point(cell.latvec.e11,cell.latvec.e22,cell.latvec.e33);
    const bool first=std::getenv("RIRS_IDEAL")!=nullptr;
    Points points(n);
    if (first)
    {
        for (int a=rank;a<nat;a+=size)
        {
            auto pool=g.grid(a,10,la,lp,cutoff,basis);
            for (size_t i=0;i<pool.size();++i) points[10*g.ao[a]+i]=pool[i]-center[a];
        }
        for (int a=0;a<nat;++a)
            MPI_Bcast(points.data()+10*g.ao[a],30*g.width(a),MPI_DOUBLE,a%size,comm);
    }
    if (rank==0) transfer(points,first);
    if (!first) MPI_Bcast(points.data(),3*n,MPI_DOUBLE,0,comm);
    Row x(n*m);
    for (int a=0;a<nat;++a)
    {
        const int offset=10*g.ao[a],count=10*g.width(a);
        for (int i=0;i<count;++i) points[offset+i]+=center[a];
    }
    for (int a=rank;a<nat;a+=size)
    {
        int offset=10*g.ao[a],count=10*g.width(a);
        Points slice(points.begin()+offset,points.begin()+offset+count);
        Row phi=g.samples(slice,cutoff,basis);
        for (int j=0;j<m;++j) std::copy_n(phi.data()+count*j,count,x.data()+j*n+offset);
    }
    MPI_Allreduce(MPI_IN_PLACE,x.data(),x.size(),MPI_DOUBLE,MPI_SUM,comm);
    Row gram=gpu.multiply(n,n,m,x,x,true);
    std::vector<Row> rhs(nat),folded(nat),v(nat),cross(nat);
    int owned=0;
    for (int a=rank;a<nat;a+=size)
    {
        owned+=g.naux(a);
        std::vector<Image> sphere;
        for (size_t j=0;j<g.images.size();++j)
            if ((g.centers[j]-center[a]).norm()<=2*cutoff) sphere.push_back(g.images[j]);
        const int p=g.naux(a),w=g.width(a);
        folded[a].resize(size_t(w)*m*p);
        stream(cv,cell,a,sphere,[&](Image b){return g.ao[b.first];},
               [&](int,int ni,int j,int nj,const double* c,int nq){
            if (nq!=p || ni!=w) throw std::runtime_error("invalid directed block");
            for (int q=0;q<p;++q)
                for (int i=0;i<w;++i)
                    for (int k=0;k<nj;++k) folded[a][j+k+m*(i+w*q)]+=2* *c++;
        });
        rhs[a]=project(gpu,x,folded[a],n,m,g.ao[a],w,p);
        v[a].resize(p*aux);
        auto vs=cv.cal_Vs(cell,{a},g.images,{{"writable_Vws",false}});
        for (const auto& entry:vs[a])
        {
            int b=entry.first.first;
            for (int q=0;q<g.naux(b);++q)
                for (int i=0;i<p;++i) v[a][i+p*(g.aux[b]+q)]+=entry.second(i,q);
        }
    }
    const double shared=stamp()-start;
    long long common_io=writes()-start_io;
    MPI_Allreduce(MPI_IN_PLACE,&common_io,1,MPI_LONG_LONG,MPI_SUM,comm);
    Row d(m*m);
    for (const auto& left:density)
        for (const auto& right:left.second)
        {
            int a=left.first,b=right.first.first;
            for (int i=0;i<g.width(a);++i)
                for (int j=0;j<g.width(b);++j)
                    d[g.ao[a]+i+m*(g.ao[b]+j)]+=right.second(i,j);
        }
    MPI_Allreduce(MPI_IN_PLACE,d.data(),d.size(),MPI_DOUBLE,MPI_SUM,comm);
    Row y=gpu.multiply(n,m,m,x,d);
    Row rho=gpu.multiply(n,n,m,x,y,true);
    for (int a=rank;a<nat;a+=size)
        cross[a]=project(gpu,y,folded[a],n,m,g.ao[a],g.width(a),g.naux(a));
    folded.clear();
    for (double radius:{3./0.529177210903,11.,13.,14.})
    {
        const auto initial=writes();
        const double before=stamp();
        Row z(size_t(n)*aux);
        int minpts=n,maxpts=0;
        for (int a=rank;a<nat;a+=size)
        {
            std::vector<int> idx;
            for (int i=0;i<n;++i)
                if (in_sphere(points[i]-center[a],periods,radius)) idx.push_back(i);
            if (radius==14 && int(idx.size())!=n) throw std::runtime_error("incomplete Gamma sphere");
            minpts=std::min(minpts,int(idx.size()));
            maxpts=std::max(maxpts,int(idx.size()));
            Row local=solver.solve(gram,rhs[a],idx,n,g.naux(a));
            std::copy(local.begin(),local.end(),z.begin()+g.aux[a]*n);
        }
        for (int a=0;a<nat;++a)
            MPI_Bcast(z.data()+n*g.aux[a],n*g.naux(a),MPI_DOUBLE,a%size,comm);
        Row left(size_t(n)*owned),right(size_t(owned)*n);
        int offset=0;
        for (int a=rank;a<nat;a+=size)
        {
            const int p=g.naux(a);
            Row vz=gpu.multiply(p,n,aux,v[a],z,true);
            std::copy_n(z.data()+n*g.aux[a],n*p,left.data()+n*offset);
            for (int j=0;j<n;++j) std::copy_n(vz.data()+j*p,p,right.data()+j*owned+offset);
            offset+=p;
        }
        Row kernel=gpu.multiply(n,n,owned,left,right);
        MPI_Allreduce(MPI_IN_PLACE,kernel.data(),kernel.size(),MPI_DOUBLE,MPI_SUM,comm);
        const double build=stamp()-before;
        double single=0,both=0;
        offset=0;
        for (int a=rank;a<nat;a+=size)
        {
            for (int q=0;q<g.naux(a);++q)
                for (int j=0;j<n;++j) single+=cross[a][j+n*q]*right[offset+q+j*owned];
            offset+=g.naux(a);
        }
        MPI_Allreduce(MPI_IN_PLACE,&single,1,MPI_DOUBLE,MPI_SUM,comm);
        for (size_t i=0;i<kernel.size();++i) both+=kernel[i]*rho[i]*rho[i];
        long long bytes=writes()-initial;
        MPI_Allreduce(MPI_IN_PLACE,&bytes,1,MPI_LONG_LONG,MPI_SUM,comm);
        MPI_Allreduce(MPI_IN_PLACE,&minpts,1,MPI_INT,MPI_MIN,comm);
        MPI_Allreduce(MPI_IN_PLACE,&maxpts,1,MPI_INT,MPI_MAX,comm);
        if (!rank)
        {
            std::printf("SWEEP first=%d radius=%.10f total_pts=%d min=%d max=%d shared=%.6f build=%.6f common_io=%lld bytes=%lld native=%.15g cross=%.15g both=%.15g\n",
                        int(first),radius,n,minpts,maxpts,shared,build,common_io,bytes,native,-2*single,-2*both);
            std::fflush(stdout);
        }
    }
}
} // namespace rirs
