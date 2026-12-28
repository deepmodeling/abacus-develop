#ifndef ABACUS_RIRS_FINE_H
#define ABACUS_RIRS_FINE_H
#include "kernels.h"
#include "config.h"
#include "bloch.h"
#include "transfer.h"
#include "gpu.h"
#include "sampling.h"
#include <memory>
#include <type_traits>
#include "quadrature.h"
#include "partition.h"
#include "becke_sampling.h"
#include "orbital_grid.h"
#include "coulomb_projection.h"
namespace rirs {

// Retain sampling buffers only for the current exchange pass.
struct GridWorkspace
{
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
};

// Cache immutable orbital samples across forward and reverse Bloch passes.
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

    Batch* lookup(size_t index,size_t elements,bool center)
    {
        if (index<blocks.size()) return blocks[index].get();
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess)
            throw std::runtime_error("cannot query RI-RS sampling memory");
        const size_t bytes=checked_product(elements,sizeof(double));
        blocks.emplace_back();
        const size_t cap = center ? total/2 : std::min(total/4, size_t(1)<<30);
        if (bytes<=cap && cached<=cap-bytes && available>bytes+total/3)
        {
            blocks.back()=std::make_shared<Batch>();
            cached+=bytes;
        }
        return blocks.back().get();
    }
};

// Reuse samples while different row panels traverse the same centre.
struct DirectCenter
{
    int atom = -1;
    int tile = 0;
    Samples samples;
};

struct GridPass
{
    Samples& cache;
    TransferTile& tile;
    const Mesh& mesh;
    const std::vector<CellIndex>& shifts;
    const std::vector<int>& support;
};

template<bool bloch_samples,class Basis,class Aux>
void fine_rhs(cublasHandle_t handle, const Basis& basis,const Aux& aux,const Geometry& g,const Row& x,int n,
              int rank,int size,Row& rhs,std::vector<Row>* cache,bool reverse,Row* forces,const GridPass* pass,
              const PotentialData& field,const RirsConfig& config,DirectCenter* direct)
{
    Samples single_rank;
    Samples& samples = pass ? pass->cache : (direct ? direct->samples : single_rank);
    GridWorkspace& work = samples.workspace;
    constexpr int iterations=bloch_samples?2:3;
    const std::vector<int>& columns=g.ao;
    const std::vector<int>& right=g.aux;
    const int m=columns.back();
    const int p=right.back();
    const int nat=g.type.size();
    const GridPlan& plan=config.grid;
    Row tables;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    orbital_tables(basis,&aux,g,plan,tables,offsets,counts);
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
    const bool local=bloch_samples || config.compact;
    if (!bloch_samples)
    {
        dx.load(x);
        if (!forces) dr.load(rhs);
    }
    const int ordinary_limit=n>10000 || (!bloch_samples && p>10000)?4096:16384;
    // The force kernel needs one writable copy of both sample arrays.
    int limit=bloch_samples?std::min(ordinary_limit,transfer_points(size_t(m)+p)):ordinary_limit;
    std::shared_ptr<Potential> site_projection;
    const bool split = !bloch_samples && field.stride;
    const std::vector<RadialShells> quadrature = radial_shells(g, plan);
    dt.load(tables);
    if(forces && !bloch_samples)
    {
        const size_t pack_size=local ? size_t(n)*m : 0;
        if (direct && direct->tile) limit=direct->tile;
        else
        {
            limit=sampling_tile_points(pack_size,size_t(m)+p+size_t(2)*n+5,2048);
            if (direct) direct->tile=limit;
        }
    }
    const int begin = direct ? direct->atom : 0;
    const int end = direct ? begin + 1 : int(cache->size());
    BeckeSampling becke(plan,bloch_samples);
    size_t block=0;
    for(int a=begin;a<end;++a)
    {
        Point center;
        for(size_t j=0;j<g.images.size();++j)
            if(g.images[j]==Image{a,{0,0,0}}) center=g.centers[j];
        Row temporary;
        Row& pts=cache?cache->at(a):temporary;
        const RadialShells& shells=quadrature[g.type[a]];
        std::unique_ptr<PartitionSites> sites;
        if(pts.empty() || forces) sites.reset(new PartitionSites(g,a,center,plan));
        const bool device_partition=sites && becke.prepare(*sites);
        if (pts.empty())
        {
            const int first = bloch_samples ? rank : 0;
            const int step = bloch_samples ? size : 1;
            becke.screen<iterations>(plan, shells, *sites, center, nat, first, step, device_partition, pts);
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
                for(size_t j=0;j<atoms.size();++j)
                {
                    Point c(images[7*j],images[7*j+1],images[7*j+2]);
                    const int b=atoms[j];
                    double lower=(center-c).norm()-radius-1e-10;
                    if(lower>images[7*j+6]) continue;
                    if(lower<=g.ao_radius[g.type[b]]) used[b]=true;
                    batch_images.insert(batch_images.end(),images.data()+7*j,images.data()+7*j+7);
                    batch_atoms.push_back(b);
                }
                di.load(batch_images);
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
            }
            const size_t elements=size_t(s)*(size_t(m)+p);
            const bool cacheable = bloch_samples || (direct && (!forces || split));
            Samples::Batch* saved = cacheable ? samples.lookup(block,elements,!bloch_samples) : nullptr;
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
                split_grid(handle,field,s,p,image_count,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,
                      map.data,m,a,origin,nullptr,nat,site_projection);
            const int count=sampled || split ? -image_count : image_count;
            if (bloch_samples)
            {
                if (!pass->support.empty())
                {
                    const int ao = pass->tile.transfers.front().ao;
                    pass->tile.panel.select(pass->mesh, pass->shifts, pass->support, mapping, m, ao);
                }
                pass->tile.prepare(o.data,n,s,active,ionic);
                pass->tile.run(handle,n,s,count,m,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,
                               dr.data,map.data,active,packed.data,reverse,forces,a,origin,nat);
            }
            else
                fine_batch(handle,n,m,p,s,count,dq.data,di.data,dt.data,orbitals.data,auxiliary.data,dx.data,
                           o.data,dr.data,map.data,active,packed.data,reverse,ionic);
            if(forces)
            {
                if (split)
                    split_grid(handle,field,s,p,image_count,dq.data,di.data,dt.data,phi.data,psi.data,
                          map.data,m,a,origin,forces,nat,site_projection);
                const int skip=device_partition?s:0;
                if(device_partition) becke.accumulate(s,nat,dq.data,dr.data,*forces);
                Row bars(s+3*image_atoms.size()-skip);
                const size_t bytes=bars.size()*sizeof(double);
                const double* grad_start=dr.data+skip;
                if(cudaMemcpy(bars.data(),grad_start,bytes,cudaMemcpyDeviceToHost)!=cudaSuccess)
                    throw std::runtime_error("ionic adjoint");
                const Row& selected_images_data=local?batch_images:images;
                for(size_t i=0;i<image_atoms.size();++i)
                {
                    const double* c=selected_images_data.data()+7*i;
                    const Point separation=Point(c[0],c[1],c[2])-center;
                    const size_t base=s-skip+3*i;
                    const Point grad(bars[base],bars[base+1],bars[base+2]);
                    add_image_force(*forces,nat,a,image_atoms[i],separation,grad);
                }
                const double* batch_points=pts.data()+4*start;
                if(!device_partition) partition_force<iterations>(nat,*sites,s,batch_points,bars.data(),*forces);
            }
        }
    }
    if(!bloch_samples && !forces && cudaMemcpy(rhs.data(),dr.data,rhs.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("fine grid failed");
}
}
#endif
