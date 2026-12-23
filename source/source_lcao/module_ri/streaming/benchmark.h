#ifndef ABACUS_RIRS_BENCHMARK_H
#define ABACUS_RIRS_BENCHMARK_H
#include "fine.h"
#include "fourier.h"
#include "support.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_device.h"
#include <functional>

class UnitCell;

namespace rirs
{
inline double barrier(MPI_Comm comm)
{
    Parallel::barrier(Parallel::ParaWorld::make_mpi("rirs",comm));
    return grid_seconds();
}

struct Kernel
{
    explicit Kernel(bool strain_in) : strain(strain_in) {}

    const bool strain;
    std::function<void(const Row&,Row&,bool)> integrate;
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

template<class CV, class Cell, class Orbitals>
void prepare(CV& cv, const Cell& cell, const Orbitals& basis, int lp, double cutoff,
             MPI_Comm comm, Kernel& k)
{
    const Parallel::ParaWorld world=Parallel::ParaWorld::make_mpi("rirs",comm);
    const int rank=world.rank();
    const int size=world.size();
    const int nat=cell.nat;
    const char* density=std::getenv("RIRS_ALPHA");
    if ((nat!=40 && nat!=135) || !density)
        throw std::invalid_argument("Expected adaptive Gamma BTO40 or BTO135 with RIRS_ALPHA");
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
        const double sites=nat==40?4.:6.;
        for (Point& pt:ideal.centers)
        {
            const Point fractional=(pt/cell.lat0)*inverse;
            for (int j=0;j<3;++j) pt[j]=3.775*std::round(sites*fractional[j]);
        }
    }
    Points offsets(n);
    if (paired && !initial)
    {
        if (!rank) transfer(offsets,false);
        Parallel_Common::bcast_data(reinterpret_cast<double*>(offsets.data()),3*n,comm);
    }
    k.points.resize(n);
    k.x.resize(size_t(n)*m);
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
    Parallel_Common::reduce_data(k.x.data(),k.x.size(),comm);

    k.comm=comm;
    k.rank=rank;
    k.ranks=size;
    k.ao=g.ao;
    k.shared_fit=std::getenv("RIRS_SHARED_FIT");
    k.metric_width=g.aux.back();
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
    std::vector<Row> points(nat);
    k.integrate=[&cv,&basis,g,n,rank,size,points](const Row& a,Row& b,bool back) mutable {
        fine_rhs(basis,cv.raw_basis(true),g,a,n,rank,size,b,&points,back,nullptr);
    };
    const double elapsed=barrier(comm)-start;
    std::printf("RIRS_IO,prepare,%d,%.9g,%lld\n",rank,elapsed,writes()-before);
}
} // namespace rirs
#endif
