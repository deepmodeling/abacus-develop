#ifndef ABACUS_RIRS_KERNEL_H
#define ABACUS_RIRS_KERNEL_H
#include "fine.h"
#include "fourier.h"
#include "distributed_linalg.h"
#include "support.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_device.h"
#include <functional>
#include <memory>
#ifdef __CUSOLVERMP
#include "source_hsolver/kernels/cusolvermp_context.h"
#endif

class UnitCell;

namespace rirs
{
inline double barrier(MPI_Comm comm)
{
    Parallel::barrier(Parallel::ParaWorld::make_mpi("rirs",comm));
    return grid_seconds();
}

inline void release_ks_solver()
{
#ifdef __CUSOLVERMP
    if (std::getenv("RIRS_KS_RELEASE"))
        hsolver::release_cusolvermp_contexts();
#endif
}

struct ExchangeHistory;
struct BlochExchange;
struct Kernel
{
    ReferenceGrid reference;
    RadialTable radial;
    std::shared_ptr<BlochExchange> bloch;
    std::shared_ptr<ExchangeHistory> exchange_history;
    bool extrapolated=false;
    bool confirm=false;
    // Recreate the same immutable distribution after releasing GPU workspaces.
    distributed::ProcessGrid grid() const
    {
        const int n=dimension(points.size());
        return distributed::fit_layout(rank,ranks,n,metric_width);
    }
    std::vector<int> rows;
    Kernel(bool strain_in,const UnitCell& lattice) : strain(strain_in), cell(&lattice) {}

    const bool strain;
    std::function<void(const Row&,Row&,bool,Row*)> integrate;
    const UnitCell* cell=nullptr;
    Row x;
    Row kernel;
    Points points;
    std::vector<Row> densities;
    std::vector<int> ao;
    MPI_Comm comm;
    bool differentiated=false;
    int rank=0;
    int ranks=1;
    int metric_width=0;
};

inline void require_atoms(int nat)
{
    if (nat<=0) throw std::invalid_argument("RI-RS requires at least one atom");
}

template<class CV, class Cell, class Orbitals>
void prepare(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
             MPI_Comm comm, Kernel& k)
{
    const Parallel::ParaWorld world=Parallel::ParaWorld::make_mpi("rirs",comm);
    const int rank=world.rank();
    const int size=world.size();
    const int nat=cell.nat;
    require_atoms(nat);
    const char* density=std::getenv("RIRS_ALPHA");
    if (!density) throw std::invalid_argument("RI-RS requires RIRS_ALPHA");
    const int alpha=std::stoi(density);
    if (alpha<=0) throw std::invalid_argument("Invalid RI-RS interpolation density");
    const long long before=writes();
    const double start=barrier(comm);
    const Geometry g(cell,cv,basis);
    const int m=g.ao.back();
    const int n=dimension(size_t(alpha)*m);
    const int p=g.aux.back();
    const distributed::ProcessGrid shape=distributed::fit_layout(rank,size,n,p);
    size_t available=0;
    size_t total=0;
    if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
        throw std::runtime_error("RI-RS cannot query available device memory");
    k.points=k.reference.sample(g,basis,alpha,lp,cutoff,rank,size,comm);
    k.radial.sphere.reference=k.reference.lattice;
    k.radial.sphere.radius=reciprocal_cutoff(cv.raw_basis(false),k.radial.omega);
    if (!rank)
        std::printf("RIRS_GAMMA,n=%d,p=%d,grid=%dx%d,block=%d,free=%zu,omega=%.12g,Gmax=%.12g\n",
                    n,p,shape.nr,shape.nc,shape.block,available,k.radial.omega,k.radial.sphere.radius);
    k.comm=comm;
    k.rank=rank;
    k.ranks=size;
    k.ao=g.ao;
    k.metric_width=p;
    k.rows=shape.sampling_rows(n);
    {
        const int local=k.rows.size();
        k.x.resize(size_t(local)*m);
        #pragma omp parallel for schedule(dynamic)
        for (size_t start=0; start<size_t(local); start+=shape.sample_block)
        {
            const int width=std::min<size_t>(shape.sample_block,local-start);
            const int offset=k.rows[start];
            const Points batch(k.points.begin()+offset,k.points.begin()+offset+width);
            const Row values=g.samples(batch,cutoff,basis);
            for (int j=0;j<m;++j)
                std::copy_n(values.data()+size_t(j)*width,width,k.x.data()+size_t(j)*local+start);
        }
        distributed::Grid grid(shape);
        Row v=distributed_fourier(cv,cell,shape,nullptr,false,k.radial);
        distributed::Matrix metric(grid,k.metric_width,k.metric_width);
        metric.load(v);
        Row().swap(v);
        distributed::whiten(metric,k.kernel);
        std::printf("BLOCK_GRID,%d,%d,%d,%d,%d,%zu\n",rank,n,m,k.metric_width,local,metric.elements);
    }
    std::vector<Row> points(nat);
    k.integrate=[&cv,&basis,&k,g,rank,size,points](const Row& a,Row& b,bool back,Row* forces) mutable {
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("RI-RS sampling memory");
        const int batches=sample_batch_count(k.rows.size(),g.ao.back(),g.aux.back(),available);
        sample_in_batches(a,k.rows,b,batches,[&](const Row& input,const std::vector<int>& rows,Row& output) {
            const int local=rows.size();
            fine_rhs<false>(basis,cv.raw_basis(true),g,input,local,rank,size,output,&points,back,forces,nullptr);
        });
    };
    const double elapsed=barrier(comm)-start;
    std::printf("RIRS_IO,prepare,%d,%.9g,%lld\n",rank,elapsed,writes()-before);
}
} // namespace rirs
#endif
