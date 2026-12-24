#ifndef ABACUS_RIRS_TRANSFER_FIT_H
#define ABACUS_RIRS_TRANSFER_FIT_H
#include "kernel.h"
#include "bloch_grid.h"
#include "bloch_samples.h"
#include "transfer_solve.h"
#include "q_group.h"
#include "source_base/parallel_comm.h"

namespace rirs
{
struct TransferFit
{
    RadialTable radial;
    int rank;
    int size;
    MPI_Comm comm;
    MPICommGroup group;
    std::vector<int> transfers;

    explicit TransferFit(MPI_Comm communicator) : comm(communicator), group(communicator)
    {
        rank=group.grank;
        size=group.gsize;
    }

    void divide(const Mesh& mesh, const Geometry& g, const ImageGrid& fine, int n, bool ionic)
    {
        int parts=1;
        for (int q=0; q<mesh.count; ++q)
            if (mesh.opposite(q)!=q) parts=2;
        const int images=dimension(fine.shifts.size());
        const size_t cache=size_t(1)<<30;
        const TransferMemory budget={n,g.ao.back(),g.aux.back(),mesh.count,images,fine.components,
                                     parts,ionic,distributed::mp_available,cache};
        size_t free=0;
        size_t total=0;
        distributed::check(cudaMemGetInfo(&free,&total),"Bloch memory budget");
        const Parallel::ParaWorld parent=Parallel::ParaWorld::make_mpi("rirs",comm);
        double available=free;
        Parallel::reduce_min(available,parent);
        const char* requested=std::getenv("RIRS_Q_GROUP_SIZE");
        const int width=budget.width(size,available,requested);
        const int groups=size/width;
        group.divide_group_comm(groups);
        transfers=group_transfers(mesh,group.my_group,groups);
        if (!group.rank_in_group)
            std::printf("RIRS_GROUP,id=%d,groups=%d,width=%d,tasks=%zu,bytes=%.0f,free=%.0f,mp=%d\n",
                        group.my_group,groups,width,transfers.size(),budget.bytes(width),available,
                        int(width>1 && distributed::mp_available));
    }

    distributed::ProcessGrid layout(int n,int p) const
    {
        distributed::ProcessGrid shape=distributed::fit_layout(group.rank_in_group,group.nprocs_in_group,n,p);
        shape.comm=group.group_comm;
        return shape;
    }

    template<class T,class CV,class Basis>
    double transfer(distributed::Grid& grid,CV& cv,const UnitCell& cell,const Basis& basis,const Basis& aux,
                    BlochSamples& samples,ImageGrid& fine,int q,bool paired,Row* forces)
    {
        const MPI_Comm local=grid.comm;
        const double start=barrier(local);
        const Mesh& mesh=samples.mesh;
        const Geometry& g=samples.g;
        const int n=samples.n;
        const int p=g.aux.back();
        const int multiplicity=mesh.multiplicity(q,paired);
        const double weight=double(multiplicity)/mesh.count;
        const Point& shift=mesh.transfers[q];
        const bool strain=forces && forces->size()>size_t(3)*cell.nat;
        PotentialData field;
        if (radial.split.gamma)
        {
            const Basis& bare=cv.raw_basis(false);
            const bool complex_transfer=sizeof(T)==sizeof(Complex);
            build_potential(field,radial.split,g,shift,complex_transfer,radial.sphere.reference,
                            fine.centers,bare,radial.radial,strain);
        }
        distributed::TransferRows<T> rows;
        Row scale;
        samples.overlap(q,paired,rows.gram,scale,nullptr,grid.domain);
        const double coarse=barrier(local);
        fine.integrate(basis,aux,mesh,g,q,samples.rows,weight,samples.density,nullptr,rows.rhs,nullptr,field);
        fine.release_workspace();
        const double forward=barrier(local);
        std::vector<T> metric;
        std::vector<T> adjoint;
        const std::vector<T>* empty=nullptr;
        shifted_metric(cv,cell,grid,shift,radial,empty,false,metric);
        const double projected=barrier(local);
        std::vector<T>* response=forces ? &adjoint : nullptr;
        const double value=distributed::solve_transfer(grid,n,p,scale,rows,metric,response);
        const double solved=barrier(local);
        if (forces)
        {
            const Row grad=shifted_metric(cv,cell,grid,shift,radial,&adjoint,strain,metric);
            for (size_t i=0; i<grad.size(); ++i) (*forces)[i]-=weight*grad[i];
            std::vector<T>().swap(adjoint);
        }
        for (double& entry:rows.diagonal) entry*=weight;
        samples.overlap(q,paired,rows.gram,scale,&rows.diagonal,grid.domain);
        std::vector<T>().swap(rows.gram);
        const double backward=barrier(local);
        const double factor=forces ? weight : 2.*weight;
        fine.integrate(basis,aux,mesh,g,q,samples.rows,factor,samples.density,&samples.adjoint,rows.rhs,forces,field);
        fine.release_workspace();
        const double end=barrier(local);
        if (!grid.rank)
        {
            std::printf("RIRS_Q,q=%d,mult=%d,parts=%zu,ionic=%d,coarse=%.9g,forward=%.9g,metric=%.9g,"
                        "solve=%.9g,response=%.9g,grid_back=%.9g,total=%.9g,energy=%.15g,group=%d\n",
                        q,multiplicity,sizeof(T)/sizeof(double),int(forces!=nullptr),coarse-start,
                        forward-coarse,projected-forward,solved-projected,backward-solved,end-backward,
                        end-start,weight*value,group.my_group);
            std::fflush(stdout);
        }
        return weight*value;
    }

    template<class CV,class Basis>
    double solve(CV& cv,const UnitCell& cell,const Basis& basis,const Basis& aux,
                 BlochSamples& samples,ImageGrid& fine,const SpinDensity& density,Row* forces)
    {
        release_ks_solver();
        if (transfers.empty()) return 0.;
        const Mesh& mesh=samples.mesh;
        const int p=samples.g.aux.back();
        const distributed::ProcessGrid shape=layout(samples.n,p);
        distributed::Grid grid(shape);
        samples.contract_density(density,grid.rank,grid.size,grid.comm);
        // Uniform stars and real auxiliary functions imply conjugate G, B
        // and V. Keep the full loop for twists without a time-reversed k.
        const bool paired=mesh.real_boundary();
        double energy=0.;
        for (int q:transfers)
        {
            if (mesh.opposite(q)==q)
                energy+=transfer<double>(grid,cv,cell,basis,aux,samples,fine,q,paired,forces);
            else
                energy+=transfer<Complex>(grid,cv,cell,basis,aux,samples,fine,q,paired,forces);
        }
        if (!std::isfinite(energy)) throw std::runtime_error("nonfinite Bloch exchange energy");
        // Each transfer's energy was already reduced inside its matrix grid.
        return grid.rank ? 0. : energy;
    }
};
}
#endif
