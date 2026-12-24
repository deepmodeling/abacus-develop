#ifndef ABACUS_RIRS_FINE_H
#define ABACUS_RIRS_FINE_H
#include <dlfcn.h>
#include "contract.h"
#include "sample.h"
#include "raw_kernel.h"
#include <map>
#include <memory>
#include <type_traits>
#include "grid_plan.h"
#include "radial_shells.h"
#include "sample_rows.h"
#include "translations.h"
namespace rirs {

// Share allocations across translations of one grid, not across geometries.
struct GridWorkspace
{
    using Batch=void(*)(cublasHandle_t,int,int,int,int,int,double*,double*,double*,double*,double*,double*,double*,
                        double*,double*,int,double*,bool);
    std::unique_ptr<void,decltype(&dlclose)> lib{nullptr,&dlclose};
    cublasHandle_t handle=nullptr;
    Batch batch=nullptr;
    Buffer dt;
    Buffer di;
    Buffer dq;
    Buffer dx;
    Buffer dr;
    Buffer phi;
    Buffer psi;
    Buffer o;
    Buffer map;
    Buffer packed;

    void prepare()
    {
        if (handle) return;
        const char* path=std::getenv("RIRS_LIB");
        if (!path || !*path) throw std::invalid_argument("Missing fine_batch CUDA library path in RIRS_LIB");
        lib.reset(dlopen(path,RTLD_NOW));
        if (!lib) throw std::runtime_error(dlerror());
        batch=reinterpret_cast<Batch>(dlsym(lib.get(),"fine_batch"));
        if (!batch) throw std::runtime_error("Missing fine_batch in RIRS_LIB");
        if (cublasCreate(&handle)!=CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    }
    ~GridWorkspace() { if (handle) cublasDestroy(handle); }
};

struct Samples
{
    GridWorkspace workspace;
    struct Batch
    {
        Buffer phi;
        Buffer psi;
    };

    std::vector<std::shared_ptr<Batch>> blocks;
    size_t cached=0;

    Batch* lookup(size_t index,size_t elements)
    {
        if (index<blocks.size()) return blocks[index].get();
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("cannot query RI-RS sampling memory");
        const size_t bytes=elements*sizeof(double);
        blocks.emplace_back();
        if (cached+bytes<=total/2 && available>bytes+total/3)
        {
            blocks.back()=std::make_shared<Batch>();
            cached+=bytes;
        }
        return blocks.back().get();
    }
};

struct GridPass
{
    Samples& cache;
    size_t resident_bytes;
};

inline void partition_neighbors(const Geometry& g,int a,Point center,Points& neighbors,std::vector<int>& owners)
{
    neighbors.push_back(center);
    owners.push_back(a);
    for(size_t j=0;j<g.images.size();++j)
    {
        const double d=(g.centers[j]-center).norm();
        if(d>1e-8 && d<g.partition_radius)
        {
            neighbors.push_back(g.centers[j]);
            owners.push_back(g.images[j].first);
        }
    }
}

// The last coordinate contains the original weight, or the weight times
// its adjoint when the periodic projection has already applied it.
template<int iterations>
inline void partition_force(int nat,int a,const Points& neighbors,const std::vector<int>& owners,
                            int s,const double* points,const double* bars,Row& forces)
{
    const Point center=neighbors.front();
    #pragma omp parallel
    {
        Row local(forces.size());
        Row dist;
        Row grad;
        std::vector<int> selected;
        #pragma omp for schedule(dynamic,64)
        for(int l=0;l<s;++l)
        {
            const double* t=points+4*l;
            const Point q(t[0],t[1],t[2]);
            dist.clear();
            selected.clear();
            const double bound=(q-center).norm()+2*partition_width;
            for(size_t i=0;i<neighbors.size();++i)
            {
                const double r=(q-neighbors[i]).norm();
                if(r<bound) {dist.push_back(r);selected.push_back(i);}
            }
            const double part=partition_response<iterations>(dist,&grad);
            if(!part) continue;
            const double scale=bars ? bars[l]*t[3] : t[3];
            for(size_t i=1;i<dist.size();++i) if(grad[i] && dist[i]>1e-14)
            {
                const int j=selected[i];
                const int b=owners[j];
                const Point v=(q-neighbors[j])*(scale*grad[i]/(part*dist[i]));
                const Point separation=neighbors[j]-center;
                add_image_force(local,nat,a,b,separation,v);
            }
        }
        #pragma omp critical
        for(size_t i=0;i<forces.size();++i) forces[i]+=local[i];
    }
}

template<bool bloch_samples,class Basis,class Aux>
void fine_rhs(const Basis& basis,const Aux& aux,const Geometry& g,const Row& x,int n,
              int rank,int size,Row& rhs,std::vector<Row>* cache,bool reverse,Row* forces,const GridPass* pass,
              bool row_shard)
{
    Samples* samples_gpu=pass?&pass->cache:nullptr;
    const size_t resident=pass?pass->resident_bytes:0;
    constexpr int iterations=bloch_samples?2:3;
    const long long io_before=writes();
    const double tic=grid_seconds();
    GridWorkspace once;
    GridWorkspace& work=bloch_samples?samples_gpu->workspace:once;
    work.prepare();
    const std::vector<int>& columns=g.ao;
    const std::vector<int>& right=g.aux;
    const int m=columns.back();
    const int p=right.back();
    const int nat=g.type.size();
    for (const int t:g.type)
        if (basis[t].size()>11 || aux[t].size()>11)
            throw std::invalid_argument("RI-RS CUDA quadrature supports angular momentum l <= 10");
    Row tables;
    std::vector<int> offsets;
    std::vector<int> counts;
    std::map<int,std::vector<size_t>> samples;
    for(int a=0;a<nat;++a)
    {
        int t=g.type[a];
        std::vector<size_t>& radial=samples[t];
        size_t shell=0;
        Row desc;
        for(int which=0;which<2;++which)
        {
            const bool auxiliary=which==1;
            const typename Basis::value_type& shells=auxiliary?aux[t]:basis[t];
            int start=auxiliary?right[a]:columns[a];
            for(int l=0;l<int(shells.size());++l)
                for(const typename Basis::value_type::value_type::value_type& f:shells[l])
                {
                    if(shell==radial.size())
                    {
                        radial.push_back(tables.size());
                        for(int i=0;i<f.getNruniform();++i)
                            tables.insert(tables.end(),{f.getPsiuniform()[i],f.getDpsiuniform()[i]});
                    }
                    desc.insert(desc.end(),{f.getRcut(),f.getDruniform(),double(l),
                        double(radial[shell++]),double(auxiliary?-1-start:start)});
                    start+=2*l+1;
                }
        }
        offsets.push_back(tables.size());
        counts.push_back(desc.size()/5);
        tables.insert(tables.end(),desc.begin(),desc.end());
    }
    Buffer& dt=work.dt;
    Buffer& di=work.di;
    Buffer& dq=work.dq;
    Buffer& dx=work.dx;
    Buffer& dr=work.dr;
    Buffer& phi=work.phi;
    Buffer& psi=work.psi;
    Buffer& o=work.o;
    Buffer& map=work.map;
    Buffer& packed=work.packed;
    const bool local=std::getenv("RIRS_COMPACT");
    const bool profile=bloch_samples && std::getenv("RIRS_PROFILE");
    size_t peak=0;
    long long selected_columns=0;
    long long total_columns=0;
    long long selected_aux=0;
    long long total_aux=0;
    long long selected_images=0;
    long long total_images=0;
    if (!resident) dx.load(x);
    if (bloch_samples && !forces)
    {
        // Each translation starts at zero and overwrites the host result.
        const size_t entries=size_t(n)*(reverse?m:p);
        dr.reserve(entries);
        if (cudaMemset(dr.data,0,entries*sizeof(double))!=cudaSuccess)
            throw std::runtime_error("cannot clear the Bloch grid accumulator");
    }
    else if (!forces) dr.load(rhs);
    const GridPlan& plan=grid_plan();
    const int nr=plan.nr;
    const int na=plan.na;
    const int ordinary_limit=n>10000 || (row_shard && p>10000)?4096:16384;
    // The force kernel needs one writable copy of both sample arrays.
    int limit=bloch_samples?std::min(ordinary_limit,std::max(1,33554432/(m+p))):ordinary_limit;
    TranslationGrid folded;
    const bool translate=row_shard && local && translation_sites(g,folded);
    std::vector<RadialShells> quadrature;
    for (const std::string& element : g.species)
    {
        const bool scaled=plan.pruned || plan.map>=GridPlan::m4;
        const double bragg=scaled ? bragg_bohr(element) : 0.;
        quadrature.emplace_back(nr,na,plan.map,g.grid_radius,bragg,plan.pruned);
        if (translate) folded.offsets.push_back(quadrature.back().offsets());
    }
    size_t generated=0;
    size_t retained=0;
    size_t direct=0;
    size_t translated=0;
    if (row_shard)
    {
        Dl_info loaded{};
        if (!dladdr(reinterpret_cast<void*>(work.batch), &loaded))
            throw std::runtime_error("RI-RS quadrature library not resolved");
        const char* mode = "translation";
        if (forces) mode = translate ? "ionic-translation" : "ionic-direct";
        else if (!local) mode = "control-direct";
        else if (!translate) mode = "geometry-direct";
        std::printf("RIRS_QUADRATURE,%d,%d,%zu,%s,%s\n", rank, int(reverse), size_t(n) * p,
                    mode, loaded.dli_fname);
    }
    if(translate)
    {
        std::printf("TRANSLATION_SHAPE,%d,%d,%d,%d,%d\n", rank, folded.nx, folded.ny, folded.nz, n);
        std::printf("PERIODIC_GRID,%d,%d,%zu,%zu,%d\n",rank,folded.cells,folded.sublattices.size(),folded.aux.defects.size(),int(reverse));
        std::fflush(stdout);
        translation_grid(g,basis,aux,offsets,counts,tables,folded);
    }
    dt.load(tables);
    if(forces && row_shard && (!translate || !folded.aux.defects.empty()))
    {
        const size_t pack_size=local ? size_t(n)*m : 0;
        limit=sampling_tile_points(pack_size,m+p+2*n+5,2048);
        std::printf("IONIC_DIRECT,%d,%d,%d\n", rank, n, limit);
    }
    const int centers=bloch_samples?int(cache->size()):nat;
    size_t block=0;
    const int first=bloch_samples || row_shard?0:rank;
    const int step=bloch_samples || row_shard?1:size;
    for(int a=first;a<centers;a+=step)
    {
        Point center;
        for(size_t j=0;j<g.images.size();++j)
            if(g.images[j]==Image{a,{0,0,0}}) center=g.centers[j];
        Points neighbors{center};
        std::vector<int> owners{a};
        std::vector<int> atoms;
        Row images;
        for(size_t j=0;j<g.images.size();++j)
        {
            Point c=g.centers[j];
            double d=(c-center).norm();
            if(d>1e-8 && d<g.partition_radius) {neighbors.push_back(c);owners.push_back(g.images[j].first);}
            int b=g.images[j].first;
            int t=g.type[b];
            const double radius=std::max(g.ao_radius[t],g.aux_radius[t]);
            if(d<g.grid_radius+radius) atoms.push_back(b);
            if(d<g.grid_radius+radius)
                images.insert(images.end(),{c.x,c.y,c.z,double(offsets[b]),double(counts[b]),
                    double(std::max(basis[t].size(),aux[t].size())-1),radius});
        }
        if(!local) di.load(images);
        Row temporary;
        Row& pts=cache?cache->at(a):temporary;
        const RadialShells& shells=quadrature[g.type[a]];
        if(pts.empty())
        {
            std::vector<Row> rings(nr);
            #pragma omp parallel for schedule(dynamic)
            for(int j=0;j<nr;++j)
            {
                if (bloch_samples && j%size!=rank) continue;
                const RadialShell& shell=shells[j];
                const double r=shell.radius;
                for(int k=0;k<shell.count;++k)
                {
                    const Point q=center+r*shell.rule->get_grid_coor()[k];
                    const double w=partition<iterations>(q,neighbors)*shell.dr*r*r*shell.rule->get_weight()[k];
                    if(std::abs(w)>plan.cut) rings[j].insert(rings[j].end(),{q.x,q.y,q.z,w});
                }
            }
            for(const Row& ring:rings) pts.insert(pts.end(),ring.begin(),ring.end());
        }
        generated+=shells.size();
        retained+=pts.size()/4;
        if(translate && folded.family[a]>=0)
        {
            translation_site(folded,a,pts);
            continue;
        }
        for(int start=0;start<int(pts.size()/4);start+=limit)
        {
            int s=std::min(limit,int(pts.size()/4)-start);
            direct+=s;
            dq.load(Row(pts.begin()+4*start,pts.begin()+4*(start+s)));
            Row mapping;
            Row batch_images;
            std::vector<int> batch_atoms;
            int active=m;
            if(local)
            {
                double radius=0;
                for(int j=start;j<start+s;++j)
                    radius=std::max(radius,(center-Point(pts[4*j],pts[4*j+1],pts[4*j+2])).norm());
                std::vector<bool> used(nat);
                std::vector<bool> used_aux(nat);
                for(size_t j=0;j<atoms.size();++j)
                {
                    Point c(images[7*j],images[7*j+1],images[7*j+2]);
                    const int b=atoms[j];
                    double lower=(center-c).norm()-radius-1e-10;
                    if(lower>images[7*j+6]) continue;
                    if(lower<=g.ao_radius[g.type[b]]) used[b]=true;
                    if(lower<=g.aux_radius[g.type[b]]) used_aux[b]=true;
                    batch_images.insert(batch_images.end(),images.data()+7*j,images.data()+7*j+7);
                    batch_atoms.push_back(b);
                }
                di.load(batch_images);
                selected_images+=size_t(s)*batch_atoms.size();
                total_images+=size_t(s)*atoms.size();
                for(int b=0;b<nat;++b)
                    if(used_aux[b]) selected_aux+=size_t(s)*(right[b+1]-right[b]);
                total_aux+=size_t(s)*p;
                mapping.assign(m,-1.);
                for(int b=0;b<nat;++b) if(used[b])
                    for(int j=columns[b];j<columns[b+1];++j)
                    {
                        mapping[j]=mapping.size()-m;
                        mapping.push_back(j);
                    }
                active=mapping.size()-m;
                if(!active) throw std::runtime_error("empty AO support");
                map.load(mapping);
                packed.reserve(size_t(n)*active);
                selected_columns+=size_t(s)*active;
                total_columns+=size_t(s)*m;
            }
            const size_t elements=size_t(s)*(m+p);
            Samples::Batch* saved=bloch_samples?samples_gpu->lookup(block,elements):nullptr;
            ++block;
            const bool sampled=saved && saved->phi.data;
            Buffer& orbitals=saved && !forces?saved->phi:phi;
            Buffer& auxiliary=saved && !forces?saved->psi:psi;
            orbitals.reserve(size_t(s)*m);
            auxiliary.reserve(size_t(s)*p);
            // ionic_sample consumes its inputs when writing the sample adjoints.
            if (forces && sampled)
            {
                const size_t ao_bytes=size_t(s)*m*sizeof(double);
                const size_t aux_bytes=size_t(s)*p*sizeof(double);
                if (cudaMemcpy(phi.data,saved->phi.data,ao_bytes,cudaMemcpyDeviceToDevice)!=cudaSuccess ||
                    cudaMemcpy(psi.data,saved->psi.data,aux_bytes,cudaMemcpyDeviceToDevice)!=cudaSuccess)
                    throw std::runtime_error("cannot copy cached orbital samples");
            }
            const size_t scratch=size_t(s)*(reverse?2*n:n);
            o.reserve(scratch);
            const std::vector<int>& image_atoms=local?batch_atoms:atoms;
            int image_count=image_atoms.size();
            if(forces) dr.reserve(s+3*image_atoms.size());
            const int mode=forces?-100000-n:reverse?-n:n;
            const int count=sampled?-image_count:image_count;
            if (profile)
            {
                const size_t fields=sizeof(double)*(phi.capacity+psi.capacity);
                const size_t other=resident+sizeof(double)*(dt.capacity+di.capacity+dq.capacity+dx.capacity
                                   +dr.capacity+o.capacity+map.capacity+packed.capacity);
                const size_t held=samples_gpu->cached+fields+other;
                if (held>peak)
                {
                    peak=held;
                    size_t free_memory=0;
                    size_t total_memory=0;
                    if (cudaMemGetInfo(&free_memory,&total_memory)!=cudaSuccess)
                        throw std::runtime_error("cannot read RI-RS memory profile");
                    const char* phase=forces?"force":reverse?"reverse":"forward";
                    const size_t used=total_memory-free_memory;
                    std::printf("RIRS_MEMORY,%s,%d,%zu,%zu,%zu,%zu\n",phase,rank,samples_gpu->cached,fields,other,used);
                }
            }
            work.batch(work.handle,mode,m,p,s,count,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,dx.data,
                       o.data,dr.data,map.data,active,packed.data,false);
            if(forces)
            {
                Row bars(s+3*image_atoms.size());
                if(cudaMemcpy(bars.data(),dr.data,bars.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess)
                    throw std::runtime_error("ionic adjoint");
                const Row& selected_images_data=local?batch_images:images;
                for(size_t i=0;i<image_atoms.size();++i)
                {
                    const double* c=selected_images_data.data()+7*i;
                    const Point separation=Point(c[0],c[1],c[2])-center;
                    const Point grad(bars[s+3*i],bars[s+3*i+1],bars[s+3*i+2]);
                    add_image_force(*forces,nat,a,image_atoms[i],separation,grad);
                }
                const double* batch_points=pts.data()+4*start;
                partition_force<iterations>(nat,a,neighbors,owners,s,batch_points,bars.data(),*forces);
            }
        }
    }
    if(translate)
    {
        di.clear();
        phi.clear();
        psi.clear();
        packed.clear();
        o.clear();
        for(Sublattice& group:folded.sublattices)
        {
            const int count=quadrature[group.type].size();
            for(int i=0;i<count;++i)
                for(const SiteSamples& site:group.sites)
                    if(!site.weights.empty() && site.weights[i])
                    {
                        group.kept.push_back(i);
                        break;
                    }
            translated+=group.kept.size()*folded.cells;
        }
        if(forces)
        {
            using Grad=void(*)(cublasHandle_t,int,int,int,double*,double*,TranslationGrid&,double*,double*);
            Grad gradient=reinterpret_cast<Grad>(dlsym(work.lib.get(),"periodic_response"));
            if(!gradient) throw std::runtime_error(dlerror());
            double* strain=forces->size()>size_t(3*nat) ? forces->data()+3*nat : nullptr;
            gradient(work.handle,n,m,p,dx.data,dt.data,folded,forces->data(),strain);
            for(const Sublattice& group:folded.sublattices)
                for(const SiteSamples& site:group.sites) if(site.atom>=0)
                {
                    const Point center(site.center[0],site.center[1],site.center[2]);
                    Points neighbors;
                    std::vector<int> owners;
                    partition_neighbors(g,site.atom,center,neighbors,owners);
                    Row pts;
                    pts.reserve(4*group.kept.size());
                    for(int i:group.kept) if(site.weights[i])
                    {
                        const double* q=folded.offsets[group.type].data()+3*i;
                        pts.insert(pts.end(),{center.x+q[0],center.y+q[1],center.z+q[2],site.weights[i]});
                    }
                    partition_force<iterations>(nat,site.atom,neighbors,owners,pts.size()/4,pts.data(),nullptr,*forces);
                }
        }
        else
        {
            using Fold=void(*)(cublasHandle_t,int,int,int,double*,double*,double*,const TranslationGrid&,bool);
            Fold integrate=reinterpret_cast<Fold>(dlsym(work.lib.get(),"periodic_integrate"));
            if(!integrate) throw std::runtime_error(dlerror());
            integrate(work.handle,n,m,p,dx.data,dr.data,dt.data,folded,reverse);
        }
    }
    if(!resident && !forces && cudaMemcpy(rhs.data(),dr.data,rhs.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("fine grid failed");
    if (row_shard && std::getenv("RIRS_PROFILE"))
        std::printf("RIRS_POINTS,%d,%d,%zu,%zu,%zu,%zu\n",rank,forces?2:int(reverse),generated,retained,direct,translated);
    if(local) std::printf("SUPPORT,%d,%lld,%lld\n",rank,selected_columns,total_columns);
    if(local) std::printf("AUX_COVERAGE,%s,%d,%lld,%lld,%lld,%lld\n",
                          forces?"ionic_grid":reverse?"reverse_grid":"grid",rank,
                          selected_aux,total_aux,selected_images,total_images);
    std::printf("RIRS_IO,%s,%d,%.9g,%lld\n",forces?"ionic_grid":reverse?"reverse_grid":"grid",rank,
                grid_seconds()-tic,(long long)(writes()-io_before));
}
}
#endif
