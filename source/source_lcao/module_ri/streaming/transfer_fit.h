#ifndef ABACUS_RIRS_TRANSFER_FIT_H
#define ABACUS_RIRS_TRANSFER_FIT_H
#include "matrix_collective.h"
#include "kernel.h"
#include "bloch_grid.h"

namespace rirs
{
struct TransferFit
{
    std::vector<Row> inverse;
    RadialTable radial;
    int rank;
    int size;
    MPI_Comm comm;

    explicit TransferFit(MPI_Comm communicator) : comm(communicator)
    {
        const Parallel::ParaWorld world=Parallel::ParaWorld::make_mpi("rirs",comm);
        rank=world.rank();
        size=world.size();
    }

    template<class CV,class Cell>
    void prepare(CV& cv,const Cell& cell,const Mesh& mesh,int width)
    {
        const int p=dimension(size_t(2)*width);
        inverse.resize(mesh.count);
        for (size_t q=rank; q<mesh.cells.size(); q+=size)
        {
            Row v=transfer_fourier(cv,cell,nullptr,false,mesh.transfers[q],radial);
            Row ev;
            Row& root=inverse[q];
            root=metric_eigenvectors(std::move(v),p,ev);
            std::printf("RIRS_METRIC,q=%zu,min=%g,max=%g\n",q,ev.front(),ev.back());
            for (int j=0; j<p; ++j)
            {
                if (!(ev[j]>0) || !std::isfinite(ev[j])) throw std::runtime_error("invalid Bloch Coulomb metric");
                const double scale=1/std::sqrt(ev[j]);
                for (int i=0; i<p; ++i) root[i+size_t(j)*p]*=scale;
            }
        }
    }

    // Z = Q^-1 B V^-1/2, L = Q^-1 G Z, Q = G + lambda diag(G_R=0).
    // dF/dG = ZZ^H - LZ^H - ZL^H, plus the diagonal response at R=0.
    // Each process owns complete q blocks, including the metric response.
    template<class CV,class Cell>
    double solve(GPU& gpu,const Mesh& mesh,CV& cv,const Cell& cell,int rows,int cols,
                 Matrix& a,Matrix& rhs,Row* forces)
    {
        constexpr double lambda=1.e-8;
        const int n=dimension(size_t(2)*rows);
        const int p=dimension(size_t(2)*cols);
        const size_t nn=size_t(rows)*rows;
        const size_t np=size_t(rows)*cols;
        Row scale(n);
        for (int i=0; i<rows; ++i)
        {
            const double d=std::abs(a[size_t(i)*(rows+1)]);
            const double safe=std::max(1.e-15,d);
            scale[i]=1/safe;
            scale[i+rows]=scale[i];
        }
        Matrix gram(a.size());
        for (size_t i=0; i<a.size(); ++i) gram[i]=std::norm(a[i]);
        gram=gpu.transform(mesh,gram,false);
        Matrix projected=gpu.transform(mesh,rhs,false);
        Matrix w(a.size());
        Matrix b(rhs.size());
        Row diagonal(rows);
        double energy=0;
        SphereFit solver;
        const double weight=0.5/mesh.count;
        for (size_t q=rank; q<mesh.cells.size(); q+=size)
        {
            const Complex* gq=gram.data()+nn*q;
            const Complex* bq=projected.data()+np*q;
            const Row g=real_map(gq,rows,rows);
            const Row y=real_map(bq,rows,cols);
            const Row& root=inverse[q];
            Row z=gpu.multiply(n,p,p,y,root);
            z=solver.solve_transfer(g,std::move(z),scale,n,p,lambda);
            Row zz=gpu.multiply(n,n,p,z,z,true);
            long double value=0;
            for (size_t i=0; i<zz.size(); ++i) value+=zz[i]*g[i];
            energy+=weight*value;
            std::printf("RIRS_FIT,q=%zu,g=%g,rhs=%g,energy=%Lg\n",q,g.front(),y.front(),weight*value);
            Row l=gpu.multiply(n,p,n,g,z);
            l=solver.solve_transfer(g,std::move(l),scale,n,p,lambda);
            const Row lz=gpu.multiply(n,n,p,l,z,true);
            for (int j=0; j<n; ++j)
            {
                for (int i=0; i<n; ++i) zz[i+size_t(n)*j]-=lz[i+size_t(n)*j]+lz[j+size_t(n)*i];
                diagonal[j%rows]-=2*weight*lambda*lz[size_t(j)*(size_t(n)+1)];
            }
            Complex* wq=w.data()+nn*q;
            Complex* back=b.data()+np*q;
            complex_map(zz,rows,rows,wq);
            const Row lb=gpu.multiply(n,p,p,l,root,true);
            complex_map(lb,rows,cols,back);
            if (forces)
            {
                const Row zv=gpu.multiply(n,p,p,z,root,true);
                const Row tmp=gpu.multiply(n,p,n,g,zv);
                Row bar=gpu.multiply(p,p,n,zv,tmp,false,true);
                for (double& v:bar) v*=-weight;
                const bool strain=forces->size()>size_t(3)*cell.nat;
                const Row grad=transfer_fourier(cv,cell,&bar,strain,mesh.transfers[q],radial);
                for (size_t i=0; i<forces->size(); ++i) (*forces)[i]-=grad[i];
            }
        }
        Parallel_Common::reduce_data(&energy,1,comm);
        Parallel_Common::reduce_data(diagonal.data(),rows,comm);
        sum_matrix(w.data(),w.size(),comm);
        sum_matrix(b.data(),b.size(),comm);
        w=gpu.transform(mesh,w,true);
        for (int i=0; i<rows; ++i) w[size_t(i)*(rows+1)]+=diagonal[i];
        for (size_t i=0; i<a.size(); ++i) a[i]*=w[i].real();
        rhs=gpu.transform(mesh,b,true);
        return energy;
    }
};
}
#endif
