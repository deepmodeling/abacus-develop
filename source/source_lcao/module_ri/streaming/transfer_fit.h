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

    template<class T,class CV>
    void fit_panel(distributed::Grid& grid,CV& cv,const UnitCell& cell,BlochSamples& samples,
                   TransferPanel& panel,Row* forces)
    {
        const double start=barrier(grid.comm);
        const Mesh& mesh=samples.mesh;
        const int n=samples.n;
        const int p=samples.g.aux.back();
        const int q=panel.q;
        const bool paired=mesh.real_boundary();
        const Point& shift=mesh.transfers[q];
        const bool strain=forces && forces->size()>size_t(3)*cell.nat;
        distributed::TransferRows<T> rows;
        Row scale;
        rows.rhs.resize(size_t(samples.rows)*p);
        ImageGrid::unpack(panel.integral,rows.rhs);
        samples.overlap(q,paired,rows.gram,scale,nullptr,grid.domain);
        const double coarse=barrier(grid.comm);
        std::vector<T> metric;
        std::vector<T> adjoint;
        const std::vector<T>* empty=nullptr;
        shifted_metric(cv,cell,grid,shift,radial,empty,false,metric);
        const double projected=barrier(grid.comm);
        std::vector<T>* response=forces ? &adjoint : nullptr;
        const double value=distributed::solve_transfer(grid,n,p,scale,rows,metric,response);
        const double solved=barrier(grid.comm);
        if (forces)
        {
            const Row grad=shifted_metric(cv,cell,grid,shift,radial,&adjoint,strain,metric);
            for (size_t i=0; i<grad.size(); ++i) (*forces)[i]-=panel.weight*grad[i];
            std::vector<T>().swap(adjoint);
        }
        for (double& entry:rows.diagonal) entry*=panel.weight;
        samples.overlap(q,paired,rows.gram,scale,&rows.diagonal,grid.domain);
        ImageGrid::pack(rows.rhs,panel.integral);
        panel.coarse=coarse-start;
        panel.metric=projected-coarse;
        panel.solve=solved-projected;
        panel.response=barrier(grid.comm)-solved;
        panel.energy=panel.weight*value;
    }

    // The translated, unsplit path already folds primitive sites. Keep
    // that single-q algorithm when no Fourier complement was requested.
    int batch_size(const distributed::Grid& grid,const BlochSamples& samples,const ImageGrid& fine,
                   bool ionic) const
    {
        const char* reuse=std::getenv("RIRS_Q_REUSE");
        if (reuse && std::string(reuse)!="1" && std::string(reuse)!="0")
            throw std::invalid_argument("RIRS_Q_REUSE must be 0 or 1");
        if (!radial.split.gamma || transfers.size()<2 || (reuse && *reuse=='0')) return 1;
        size_t free=0;
        size_t total=0;
        distributed::check(cudaMemGetInfo(&free,&total),"Bloch batch budget");
        const double p=samples.g.aux.back();
        const double columns=(p+samples.m)*fine.shifts.size();
        const double points=std::min(16384.,std::max(1.,std::floor(67108864./columns)));
        const double n=samples.rows;
        const double common=(points*columns+n*samples.m*fine.shifts.size())*sizeof(double);
        const double rhs=n*p*2;
        const double scratch=points*(6*n+2*p);
        const double potential=2048*(points+2*p+ionic*std::max(points,2*p));
        const double extra=(rhs+scratch+potential)*sizeof(double)+(size_t(256)<<20);
        const double available=free-common-(size_t(2)<<30);
        int count=1;
        const int limit=std::min<int>(4,transfers.size());
        while (count<limit && (count+1)*extra<available) ++count;
        Parallel::reduce_min(count,grid.domain);
        return count;
    }

    template<class CV,class Basis>
    double batch(distributed::Grid& grid,CV& cv,const UnitCell& cell,const Basis& basis,const Basis& aux,
                 BlochSamples& samples,ImageGrid& fine,Row* forces,size_t first,size_t length)
    {
        const Mesh& mesh=samples.mesh;
        const bool paired=mesh.real_boundary();
        const bool strain=forces && forces->size()>size_t(3)*cell.nat;
        const double start=barrier(grid.comm);
        std::vector<TransferPanel> panels(length);
        for (size_t k=0;k<length;++k)
        {
            TransferPanel& panel=panels[k];
            const int q=transfers[first+k];
            panel.q=q;
            panel.parts=mesh.opposite(q)==q ? 1 : 2;
            panel.weight=double(mesh.multiplicity(q,paired))/mesh.count;
            if (radial.split.gamma)
            {
                const Basis& bare=cv.raw_basis(false);
                const bool complex_transfer=panel.parts==2;
                build_potential(panel.field,radial.split,samples.g,mesh.transfers[q],complex_transfer,
                                radial.sphere.reference,fine.centers,bare,radial.radial,strain);
            }
        }
        const double prepared=barrier(grid.comm);
        fine.integrate(basis,aux,mesh,samples.g,panels,samples.rows,samples.density,nullptr,nullptr,
                       group.my_group,grid.rank);
        const double forward=barrier(grid.comm)-prepared;
        double energy=0.;
        for (TransferPanel& panel:panels)
        {
            if (panel.parts==1) fit_panel<double>(grid,cv,cell,samples,panel,forces);
            else fit_panel<Complex>(grid,cv,cell,samples,panel,forces);
            energy+=panel.energy;
        }
        const double backward=barrier(grid.comm);
        fine.integrate(basis,aux,mesh,samples.g,panels,samples.rows,samples.density,&samples.adjoint,forces,
                       group.my_group,grid.rank);
        const double reverse=barrier(grid.comm)-backward;
        if (!grid.rank)
        {
            // Divide shared phase times across the batch so that summing
            // per-q lines recovers the group wall time without double counting.
            for (const TransferPanel& panel:panels)
            {
                const int copies=mesh.multiplicity(panel.q,paired);
                const double coarse=panel.coarse+(prepared-start)/length;
                const double elapsed=coarse+(forward+reverse)/length+panel.metric+panel.solve+panel.response;
                std::printf("RIRS_Q,q=%d,mult=%d,parts=%d,ionic=%d,coarse=%.9g,forward=%.9g,metric=%.9g,"
                            "solve=%.9g,response=%.9g,grid_back=%.9g,total=%.9g,energy=%.15g,group=%d,nq=%zu\n",
                            panel.q,copies,panel.parts,int(forces!=nullptr),coarse,forward/length,panel.metric,
                            panel.solve,panel.response,reverse/length,elapsed,panel.energy,group.my_group,length);
            }
            std::fflush(stdout);
        }
        return energy;
    }

    template<class CV,class Basis>
    double solve(CV& cv,const UnitCell& cell,const Basis& basis,const Basis& aux,
                 BlochSamples& samples,ImageGrid& fine,const SpinDensity& density,Row* forces)
    {
        release_ks_solver();
        if (transfers.empty()) return 0.;
        const int p=samples.g.aux.back();
        const distributed::ProcessGrid shape=layout(samples.n,p);
        distributed::Grid grid(shape);
        samples.contract_density(density,grid.rank,grid.size,grid.comm);
        const bool ionic=forces!=nullptr;
        const size_t limit=batch_size(grid,samples,fine,ionic);
        double energy=0.;
        for (size_t first=0;first<transfers.size();first+=limit)
        {
            const size_t length=std::min(limit,transfers.size()-first);
            energy+=batch(grid,cv,cell,basis,aux,samples,fine,forces,first,length);
        }
        if (!std::isfinite(energy)) throw std::runtime_error("nonfinite Bloch exchange energy");
        return grid.rank ? 0. : energy;
    }
};
}
#endif
