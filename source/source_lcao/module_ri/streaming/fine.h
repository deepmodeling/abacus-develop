#ifndef ABACUS_RIRS_FINE_H
#define ABACUS_RIRS_FINE_H
#include <dlfcn.h>
#include "contract.h"
#include "transfer_tile.h"
#include "quadrature_library.h"
#include "sample.h"
#include "gpu.h"
#include <map>
#include <memory>
#include <type_traits>
#include "grid_plan.h"
#include "partition.h"
#include "radial_shells.h"
#include "sample_rows.h"
#include "translations.h"
#include "transfer_sites.h"
#include "potential.h"
namespace rirs {

// Share allocations across translations of one grid, not across geometries.
struct GridWorkspace : QuadratureLibrary
{
    using Batch=void(*)(cublasHandle_t,int,int,int,int,int,double*,double*,double*,double*,double*,double*,double*,
                        double*,double*,int,double*,bool,bool);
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
        if (batch) return;
        open(std::getenv("RIRS_LIB"));
        batch=reinterpret_cast<Batch>(dlsym(lib.get(),"fine_batch_v2"));
        if (!batch) throw std::runtime_error("Missing fine_batch_v2 in RIRS_LIB");
    }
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
    std::vector<Row> vertices;

    Batch* lookup(size_t index,size_t elements)
    {
        if (index<blocks.size()) return blocks[index].get();
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("cannot query RI-RS sampling memory");
        const size_t bytes=checked_product(elements,sizeof(double));
        blocks.emplace_back();
        const size_t cap = std::min(total/4, size_t(1)<<30);
        if (bytes<=cap && cached<=cap-bytes && available>bytes+total/3)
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
    TransferBatch& transfer;
    TransferTile& tile;
    const Geometry& primitive;
    const Points& shifts;
};

template<bool bloch_samples,class Basis,class Aux>
void fine_rhs(const Basis& basis,const Aux& aux,const Geometry& g,const Row& x,int n,
              int rank,int size,Row& rhs,std::vector<Row>* cache,bool reverse,Row* forces,const GridPass* pass,
              const PotentialData& field)
{
    Samples* samples_gpu=pass?&pass->cache:nullptr;
    const size_t resident=pass ? sizeof(double)*n*pass->transfer.ao*pass->transfer.cells*pass->transfer.components : 0;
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
    const GridPlan& plan=grid_plan();
    for (const int t:g.type)
        if (basis[t].size()>11 || aux[t].size()>11)
            throw std::invalid_argument("RI-RS CUDA quadrature supports angular momentum l <= 10");
    Row tables;
    std::vector<size_t> offsets;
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
                        {
                            double value=f.getPsiuniform()[i];
                            double slope=f.getDpsiuniform()[i];
                            if (auxiliary && (plan.smooth_aux || g.tail_width))
                            {
                                const double gap=f.getRcut()-i*f.getDruniform();
                                if (g.tail_width) taper_auxiliary(gap,g.tail_width,value,slope);
                                else smooth_auxiliary(gap,value,slope);
                            }
                            tables.insert(tables.end(),{value,slope});
                        }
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
    const bool local=bloch_samples || std::getenv("RIRS_COMPACT");
    const bool profile=bloch_samples && std::getenv("RIRS_PROFILE");
    size_t peak=0;
    long long selected_columns=0;
    long long total_columns=0;
    long long selected_aux=0;
    long long total_aux=0;
    long long selected_images=0;
    long long total_images=0;
    if (!bloch_samples)
    {
        dx.load(x);
        if (!forces) dr.load(rhs);
    }
    const int nr=plan.nr;
    const int ordinary_limit=n>10000 || (!bloch_samples && p>10000)?4096:16384;
    // The force kernel needs one writable copy of both sample arrays.
    int limit=bloch_samples?std::min(ordinary_limit,std::max(1,int(67108864/(size_t(m)+p)))):ordinary_limit;
    TranslationGrid folded;
    using SplitGrid=void(*)(cublasHandle_t,const PotentialData&,int,int,int,double*,double*,double*,double*,
                            double*,double*,int,int,const double*,Row*,int,const TranslationGrid&,
                            std::shared_ptr<SitePotential>&);
    std::shared_ptr<SitePotential> site_projection;
    SplitGrid split=nullptr;
    if (!bloch_samples && field.stride)
    {
        split=reinterpret_cast<SplitGrid>(dlsym(work.lib.get(),"split_grid_v2"));
        if (!split) throw std::runtime_error("RIRS_GAMMA requires a matching rirs_quadrature build");
    }
    const Geometry& primitive=pass ? pass->primitive : g;
    const bool projected=bloch_samples && !field.stride && !forces;
    const bool translate=(projected || !bloch_samples) && local && translation_sites(primitive,folded,plan.anchored);
    if (bloch_samples && translate)
    {
        samples_gpu->vertices.resize(cache->size());
        cache=&samples_gpu->vertices;
    }
    if (split && translate) folded.potential=&field;
    std::vector<RadialShells> quadrature;
    for (const std::string& element : g.species)
    {
        const bool scaled=plan.pruned || plan.map>=GridPlan::m4;
        const double bragg=scaled ? bragg_bohr(element) : 0.;
        quadrature.emplace_back(plan,g.grid_radius,bragg);
        if (translate) folded.offsets.push_back(quadrature.back().offsets());
    }
    size_t generated=0;
    size_t retained=0;
    size_t direct=0;
    size_t translated=0;
    if (!bloch_samples)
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
        translation_grid(primitive,basis,aux,offsets,counts,tables,folded);
    }
    dt.load(tables);
    if(forces && !bloch_samples && (!translate || !folded.aux.defects.empty()))
    {
        const size_t pack_size=local ? size_t(n)*m : 0;
        limit=sampling_tile_points(pack_size,size_t(m)+p+size_t(2)*n+5,2048);
        std::printf("IONIC_DIRECT,%d,%d,%d\n", rank, n, limit);
    }
    const int centers=bloch_samples?int(cache->size()):nat;
    size_t block=0;
    for(int a=0;a<centers;++a)
    {
        const double start_weights=pass && pass->tile.profile ? grid_seconds() : 0.;
        Point center;
        for(size_t j=0;j<g.images.size();++j)
            if(g.images[j]==Image{a,{0,0,0}}) center=g.centers[j];
        Row temporary;
        Row& pts=cache?cache->at(a):temporary;
        const RadialShells& shells=quadrature[g.type[a]];
        const bool periodic=translate && folded.family[a]>=0;
        std::unique_ptr<PartitionSites> sites;
        if(pts.empty() || (forces && !periodic)) sites.reset(new PartitionSites(g,a,center,plan));
        if(pts.empty())
        {
            std::vector<Row> rings(nr);
            #pragma omp parallel for schedule(dynamic)
            for(int j=0;j<nr;++j)
            {
                if (bloch_samples && j%size!=rank) continue;
                const RadialShell& shell=shells[j];
                const double r=shell.radius;
                PartitionPoint sample;
                for(int k=0;k<shell.count;++k)
                {
                    const Point q=center+r*shell.rule->get_grid_coor()[k];
                    const double part=sample.weight<iterations>(*sites,q,nat,0.,nullptr);
                    const double w=part*shell.dr*r*r*shell.rule->get_weight()[k];
                    if(!(std::abs(w)>plan.cut)) continue;
                    if(periodic) rings[j].insert(rings[j].end(),{double(shell.first+k),w});
                    else rings[j].insert(rings[j].end(),{q.x,q.y,q.z,w});
                }
            }
            for(const Row& ring:rings) pts.insert(pts.end(),ring.begin(),ring.end());
        }
        if (start_weights) pass->tile.counters.becke+=grid_seconds()-start_weights;
        generated+=shells.size();
        retained+=pts.size()/(periodic?2:4);
        if(periodic)
        {
            translation_site(folded,a,pts);
            continue;
        }
        std::vector<int> atoms;
        Row images;
        for(size_t j=0;j<g.images.size();++j)
        {
            Point c=g.centers[j];
            double d=(c-center).norm();
            int b=g.images[j].first;
            int t=g.type[b];
            const double radius=std::max(g.ao_radius[t],g.aux_radius[t]);
            if(d>=g.grid_radius+radius) continue;
            atoms.push_back(b);
            images.insert(images.end(),{c.x,c.y,c.z,double(offsets[b]),double(counts[b]),
                    double(std::max(basis[t].size(),aux[t].size())-1),radius});
        }
        if(!local) di.load(images);
        for(size_t start=0;start<pts.size()/4;start+=limit)
        {
            const int s=std::min<size_t>(limit,pts.size()/4-start);
            direct+=s;
            dq.load(Row(pts.begin()+4*start,pts.begin()+4*(start+s)));
            Row mapping;
            Row batch_images;
            std::vector<int> batch_atoms;
            int active=m;
            if(local)
            {
                double radius=0;
                for(size_t j=start;j<start+s;++j)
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
            const size_t elements=size_t(s)*(size_t(m)+p);
            Samples::Batch* saved=bloch_samples && !translate?samples_gpu->lookup(block,elements):nullptr;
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
            size_t scratch=size_t(s)*n*(reverse?2:1);
            if (bloch_samples)
            {
                const size_t fields=pass->tile.stride(n);
                scratch=size_t(s)*(fields+(forces?active:0));
            }
            o.reserve(scratch);
            const std::vector<int>& image_atoms=local?batch_atoms:atoms;
            const int image_count=dimension(image_atoms.size());
            if(forces) dr.reserve(s+3*image_atoms.size());
            const bool ionic=forces!=nullptr;
            const double origin[3]={center.x,center.y,center.z};
            if (split && !sampled)
                split(work.handle,field,s,p,image_count,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,
                      map.data,m,a,origin,nullptr,nat,folded,site_projection);
            const int count=sampled || split ? -image_count : image_count;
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
            if (bloch_samples)
            {
                ++pass->tile.counters.blocks;
                if (sampled) ++pass->tile.counters.cached;
                pass->tile.prepare(o.data,n,s,active,ionic);
                pass->tile.run(work.handle,n,s,count,m,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,
                               dr.data,map.data,active,packed.data,reverse,forces,a,origin,nat);
            }
            else
                work.batch(work.handle,n,m,p,s,count,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,dx.data,
                           o.data,dr.data,map.data,active,packed.data,reverse,ionic);
            if(forces)
            {
                if (split)
                    split(work.handle,field,s,p,image_count,dq.data,di.data,dt.data,phi.data,psi.data,
                          map.data,m,a,origin,forces,nat,folded,site_projection);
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
                const double start_partition=pass && pass->tile.profile ? grid_seconds() : 0.;
                partition_force<iterations>(nat,*sites,s,batch_points,bars.data(),*forces);
                if (start_partition) pass->tile.counters.becke+=grid_seconds()-start_partition;
            }
        }
    }
    if(translate)
    {
        site_projection.reset();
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
        if (bloch_samples)
            transfer_sites(work.lib.get(),work.handle,pass->tile,n,g,folded,pass->shifts,
                           offsets,counts,tables,dt.data,reverse);
        else if(forces)
        {
            using Grad=void(*)(cublasHandle_t,int,int,int,double*,double*,TranslationGrid&,double*,double*);
            Grad gradient=reinterpret_cast<Grad>(dlsym(work.lib.get(),"periodic_response"));
            if(!gradient) throw std::runtime_error(dlerror());
            double* strain=forces->size()>size_t(3)*nat ? forces->data()+size_t(3)*nat : nullptr;
            gradient(work.handle,n,m,p,dx.data,dt.data,folded,forces->data(),strain);
            for(const Sublattice& group:folded.sublattices)
                for(const SiteSamples& site:group.sites) if(site.atom>=0)
                {
                    const Point center(site.center[0],site.center[1],site.center[2]);
                    const PartitionSites sites(g,site.atom,center,plan);
                    Row pts;
                    pts.reserve(4*group.kept.size());
                    for(int i:group.kept) if(site.weights[i])
                    {
                        const double* q=folded.offsets[group.type].data()+size_t(3)*i;
                        pts.insert(pts.end(),{center.x+q[0],center.y+q[1],center.z+q[2],site.weights[i]});
                    }
                    const int retained_points=pts.size()/4;
                    partition_force<iterations>(nat,sites,retained_points,pts.data(),nullptr,*forces);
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
    if(!bloch_samples && !forces && cudaMemcpy(rhs.data(),dr.data,rhs.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("fine grid failed");
    if (std::getenv("RIRS_PROFILE"))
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
