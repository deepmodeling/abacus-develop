#ifndef ABACUS_RIRS_KERNEL_H
#define ABACUS_RIRS_KERNEL_H
#include "fine.h"
#include "fourier.h"
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
#include "distributed_linalg.h"
#endif
#include "support.h"
#include "fit_policy.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_lcao/module_ri/conv_coulomb_pot_k.h"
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
    using Basis = std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>;
    Basis extended;
    double tail_width=0.;

    template<class CV>
    const Basis& screened(const CV& cv) const
    {
        return extended.empty() ? cv.raw_basis(true) : extended;
    }

    // Own the extended tables for both integration passes and the ionic
    // adjoint. The LRI metric, image bounds and global input stay unchanged.
    void extend(const Basis& bare, const CoulombParam& settings, double omega, double lengths)
    {
        tail_width=.4/omega;
        extended.resize(bare.size());
        for (size_t t=0;t<bare.size();++t)
        {
            extended[t].resize(bare[t].size());
            for (size_t l=0;l<bare[t].size();++l)
                for (const Numerical_Orbital_Lm& f:bare[t][l])
                {
                    const int nr=f.getNr();
                    const double dr=f.get_rab().back();
                    const double ratio=screened_mesh_ratio(nr,dr,omega,lengths);
                    extended[t][l].push_back(Conv_Coulomb_Pot_K::cal_orbs_ccp(f,settings,ratio));
                }
        }
        for (ModuleBase::Sph_Bessel_Recursive::D2& table:ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
            table.release_workspace();
    }

    ReferenceGrid reference;
    RadialTable radial;
    std::shared_ptr<BlochExchange> bloch;
    std::shared_ptr<ExchangeHistory> exchange_history;
    bool extrapolated=false;
    bool confirm=false;
    // Every rank must enter distributed solves, even if it owns no samples.
    bool blocked=false;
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
    if (!density) throw std::invalid_argument("RI-RS requires RIRS_ALPHA");
    const int alpha=std::stoi(density);
    if (alpha<=0) throw std::invalid_argument("Invalid RI-RS interpolation density");
    const long long before=writes();
    const double start=barrier(comm);
    const Orbitals& auxiliary=k.screened(cv);
    const Geometry g(cell,cv,basis,auxiliary,k.tail_width);
    const int m=g.ao.back();
    const int n=alpha*m;
    const int p=g.aux.back();
    const char* setting=std::getenv("RIRS_DISTRIBUTED");
    const FitPolicy policy=fit_policy(setting);
    bool supported=false;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    supported=distributed::supports_grid(n,p,size);
#endif
    Row free_bytes(size);
    if (policy==FitPolicy::automatic && supported)
    {
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("RI-RS cannot query available device memory");
        free_bytes[rank]=available;
        Parallel_Common::reduce_data(free_bytes.data(),size,comm);
    }
    const double minimum=*std::min_element(free_bytes.begin(),free_bytes.end());
    k.blocked=distributed_fit(policy,supported,n,p,minimum);
    const bool blocked=k.blocked;
    k.rows.clear();
    k.points=k.reference.sample(g,basis,alpha,lp,cutoff,rank,size,comm);
    k.radial.sphere.reference=k.reference.lattice;
    k.radial.sphere.radius=reciprocal_cutoff(cv.raw_basis(false),k.radial.omega);
    if (!rank)
    {
        const char* path=blocked ? "distributed" : "replicated";
        std::printf("RIRS_GAMMA,%s,n=%d,p=%d,ranks=%d,free=%.0f,omega=%.12g,Gmax=%.12g\n",
                    path,n,p,size,minimum,k.radial.omega,k.radial.sphere.radius);
    }
    if (!blocked) k.x.resize(size_t(n)*m);
    for (int a=rank;!blocked && a<nat;a+=size)
    {
        const int first=alpha*g.ao[a];
        const int count=alpha*g.width(a);
        const Points samples(k.points.begin()+first,k.points.begin()+first+count);
        const Row values=g.samples(samples,cutoff,basis);
        for (int j=0;j<m;++j)
            std::copy_n(values.data()+count*j,count,k.x.data()+size_t(n)*j+first);
    }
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
        Row v=distributed_fourier(cv,cell,rank,size,nullptr,false,k.radial);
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
        Row v=fourier(cv,cell,rank,size,nullptr,false,k.radial);
        if (k.shared_fit)
            Parallel_Common::reduce_data_to_root(v.data(),v.size(),comm,0);
        else Parallel_Common::reduce_data(v.data(),v.size(),comm);
        if (!k.shared_fit || !rank)
        {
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
    k.integrate=[&auxiliary,&basis,&k,g,n,rank,size,points](const Row& a,Row& b,bool back,Row* forces) mutable {
        if (!k.blocked)
        {
            fine_rhs<false>(basis,auxiliary,g,a,n,rank,size,b,&points,back,forces,nullptr,false);
            return;
        }
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("RI-RS sampling memory");
        const int batches=sample_batch_count(k.rows.size(),g.ao.back(),g.aux.back(),available);
        sample_in_batches(a,k.rows,b,batches,[&](const Row& input,const std::vector<int>& rows,Row& output) {
            const int local=rows.size();
            fine_rhs<false>(basis,auxiliary,g,input,local,rank,size,output,&points,back,forces,nullptr,true);
        });
    };
    const double elapsed=barrier(comm)-start;
    std::printf("RIRS_IO,prepare,%d,%.9g,%lld\n",rank,elapsed,writes()-before);
}
} // namespace rirs
#endif
