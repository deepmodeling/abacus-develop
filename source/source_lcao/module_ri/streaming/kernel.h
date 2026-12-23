#ifndef ABACUS_RIRS_KERNEL_H
#define ABACUS_RIRS_KERNEL_H
#include "fine.h"
#include "fourier.h"
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
#include "distributed_linalg.h"
#endif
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
    std::shared_ptr<BlochExchange> bloch;
    std::shared_ptr<ExchangeHistory> exchange_history;
    bool extrapolated=false;
    bool confirm=false;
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
    bool shared_fit=false;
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
    const bool blocked=std::getenv("RIRS_DISTRIBUTED");
    if (!density) throw std::invalid_argument("RI-RS requires RIRS_ALPHA");
    if (blocked && k.strain)
        throw std::invalid_argument("RIRS_DISTRIBUTED does not implement stress");
#if !defined(__CUBLASMP) || !defined(__CUSOLVERMP)
    if (blocked) throw std::invalid_argument("RIRS_DISTRIBUTED requires cuBLASMp and cuSOLVERMp");
#endif
    const int alpha=std::stoi(density);
    if (alpha<=0) throw std::invalid_argument("Invalid RI-RS interpolation density");
    const long long before=writes();
    const double start=barrier(comm);
    const Geometry g(cell,cv,60.);
    int la=0;
    for (const typename Orbitals::value_type& t:basis) la=std::max(la,int(t.size())-1);
    const int m=g.ao.back();
    const int n=alpha*m;
    const bool paired=std::getenv("RIRS_GRID_SOCKET");
    const bool initial=paired && std::getenv("RIRS_IDEAL");
    Geometry ideal=g;
    if (!paired)
    {
        // Locate ideal BTO sites in fractional coordinates so shear leaves
        // the reference grid fixed. The supercells span 4 or 6 half periods.
        const decltype(cell.latvec.Inverse()) inverse=cell.latvec.Inverse();
        const Point sites(2*cell.latvec.e11,2*cell.latvec.e22,2*cell.latvec.e33);
        for (Point& pt:ideal.centers)
        {
            const Point fractional=(pt/cell.lat0)*inverse;
            for (int j=0;j<3;++j) pt[j]=3.775*std::round(sites[j]*fractional[j]);
        }
    }
    Points offsets(n);
    if (paired && !initial)
    {
        if (!rank) transfer(offsets,false);
        Parallel_Common::bcast_data(reinterpret_cast<double*>(offsets.data()),3*n,comm);
    }
    k.points.resize(n);
    if (!blocked) k.x.resize(size_t(n)*m);
    for (int a=rank;a<nat;a+=size)
    {
        const int first=alpha*g.ao[a];
        const int count=alpha*g.width(a);
        const size_t atom=std::find(g.images.begin(),g.images.end(),Image{a,{0,0,0}})-g.images.begin();
        if (!paired || initial)
        {
            const Points ref=ideal.grid(a,alpha,la,lp,cutoff,basis);
            for (int i=0;i<count;++i) offsets[first+i]=ref[i]-ideal.centers[atom];
        }
        Points p(count);
        for (int i=0;i<count;++i) p[i]=g.centers[atom]+offsets[first+i];
        std::copy(p.begin(),p.end(),k.points.begin()+first);
        if (blocked) continue;
        const Row values=g.samples(p,cutoff,basis);
        for (int j=0;j<m;++j)
            std::copy_n(values.data()+count*j,count,k.x.data()+size_t(n)*j+first);
    }
    for (int a=0;a<nat;++a)
    {
        const int first=alpha*g.ao[a];
        const int count=3*alpha*g.width(a);
        Parallel_Common::bcast_data(reinterpret_cast<double*>(k.points.data()+first),count,comm,a%size);
        if (initial)
            Parallel_Common::bcast_data(reinterpret_cast<double*>(offsets.data()+first),count,comm,a%size);
    }
    if (initial && !rank) transfer(offsets,true);
    if (!blocked) Parallel_Common::reduce_data(k.x.data(),k.x.size(),comm);

    k.comm=comm;
    k.rank=rank;
    k.ranks=size;
    k.ao=g.ao;
    k.shared_fit=!blocked && std::getenv("RIRS_SHARED_FIT");
    k.metric_width=g.aux.back();
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    if (blocked)
    {
        k.rows=distributed::sampling_rows(n,rank,size);
        const int local=k.rows.size();
        k.x.resize(size_t(local)*m);
        #pragma omp parallel for schedule(dynamic)
        for (int start=0; start<local; start+=distributed::sample_block)
        {
            const int width=std::min(distributed::sample_block,local-start);
            const int offset=k.rows[start];
            const Points batch(k.points.begin()+offset,k.points.begin()+offset+width);
            const Row values=g.samples(batch,cutoff,basis);
            for (int j=0;j<m;++j)
                std::copy_n(values.data()+size_t(j)*width,width,k.x.data()+size_t(j)*local+start);
        }
        Row v=distributed_fourier(cv,cell,rank,size,nullptr);
        distributed::Grid grid(rank,size);
        distributed::Matrix metric(grid,k.metric_width,k.metric_width);
        metric.load(v);
        Row().swap(v);
        distributed::whiten(metric,k.kernel);
        std::printf("BLOCK_GRID,%d,%d,%d,%d,%d,%zu\n",rank,n,m,k.metric_width,local,metric.elements);
    }
    else
#endif
    {
        Row v=fourier(cv,cell,rank,size,nullptr,false);
        if (k.shared_fit)
            Parallel_Common::reduce_data_to_root(v.data(),v.size(),comm,0);
        else Parallel_Common::reduce_data(v.data(),v.size(),comm);
        if (!k.shared_fit || !rank)
        {
            const int p=k.metric_width;
            Row ev;
            k.kernel=metric_eigenvectors(std::move(v),p,ev);
            for (int j=0;j<p;++j)
            {
                if (!std::isfinite(ev[j]) || ev[j]<=0) throw std::runtime_error("invalid Coulomb metric");
                const double scale=std::sqrt(ev[j]);
                for (int i=0;i<p;++i) k.kernel[i+size_t(p)*j]/=scale;
            }
        }
    }
    std::vector<Row> points(nat);
    k.integrate=[&cv,&basis,&k,g,n,rank,size,points](const Row& a,Row& b,bool back,Row* forces) mutable {
        if (k.rows.empty())
        {
            fine_rhs<false>(basis,cv.raw_basis(true),g,a,n,rank,size,b,&points,back,forces,nullptr,false);
            return;
        }
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("RI-RS sampling memory");
        const int batches=sample_batch_count(k.rows.size(),g.ao.back(),g.aux.back(),available);
        sample_in_batches(a,k.rows,b,batches,[&](const Row& input,const std::vector<int>& rows,Row& output) {
            const int local=rows.size();
            fine_rhs<false>(basis,cv.raw_basis(true),g,input,local,rank,size,output,&points,back,forces,nullptr,true);
        });
    };
    const double elapsed=barrier(comm)-start;
    std::printf("RIRS_IO,prepare,%d,%.9g,%lld\n",rank,elapsed,writes()-before);
}
} // namespace rirs
#endif
