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
namespace rirs {

template<class Basis,class Aux>
void fine_rhs(const Basis& basis,const Aux& aux,const Geometry& g,const Row& x,int n,
              int rank,int size,Row& rhs,std::vector<Row>* cache,bool reverse,Row* forces)
{
    const long long io_before=writes();
    const double tic=grid_seconds();
    using Fn=void(*)(cublasHandle_t,int,int,int,int,int,double*,double*,double*,double*,double*,double*,double*,double*,
                     double*,int,double*,bool);
    const char* path=std::getenv("RIRS_LIB");
    if(!path || !*path) throw std::invalid_argument("Missing fine_batch CUDA library path in RIRS_LIB");
    std::unique_ptr<void,decltype(&dlclose)> lib(dlopen(path,RTLD_NOW),&dlclose);
    if(!lib) throw std::runtime_error(dlerror());
    Fn batch=reinterpret_cast<Fn>(dlsym(lib.get(),"fine_batch"));
    if(!batch) throw std::runtime_error("Missing fine_batch in RIRS_LIB");
    cublasHandle_t h;
    if(cublasCreate(&h)!=CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    std::unique_ptr<typename std::remove_pointer<cublasHandle_t>::type,decltype(&cublasDestroy)> handle(h,&cublasDestroy);
    const std::vector<int>& columns=g.ao;
    const std::vector<int>& right=g.aux;
    const int m=columns.back();
    const int p=right.back();
    const int nat=g.type.size();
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
    const bool local=std::getenv("RIRS_COMPACT");
    long long selected_columns=0;
    long long total_columns=0;
    long long selected_aux=0;
    long long total_aux=0;
    long long selected_images=0;
    long long total_images=0;
    dt.load(tables);
    dx.load(x);
    if(!forces) dr.load(rhs);
    const GridPlan& plan=grid_plan();
    const int nr=plan.nr;
    const int na=plan.na;
    const int limit=n>10000?4096:16384;
    ModuleBase::Lebedev_laikov_grid leb(na);
    leb.generate_grid_points();
    for(int a=rank;a<nat;a+=size)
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
            if(d>1e-8 && d<25) {neighbors.push_back(c);owners.push_back(g.images[j].first);}
            int b=g.images[j].first;
            int t=g.type[b];
            double radius=std::max(10.,aux[t][0][0].getRcut());
            if(d<10+radius) atoms.push_back(b);
            if(d<10+radius)
                images.insert(images.end(),{c.x,c.y,c.z,double(offsets[b]),double(counts[b]),
                    double(std::max(basis[t].size(),aux[t].size())-1),radius});
        }
        if(!local) di.load(images);
        Row temporary;
        Row& pts=cache?cache->at(a):temporary;
        if(pts.empty())
        {
            std::vector<Row> rings(nr);
            #pragma omp parallel for schedule(dynamic)
            for(int j=0;j<nr;++j)
            {
                double u=M_PI*(j+.5)/nr;
                double r=5*(1-std::cos(u));
                double dr=5*M_PI*std::sin(u)/nr;
                if(plan.map==1)
                {
                    double v=(j+.5)/nr;
                    r=10*v*v;
                    dr=20*v/nr;
                }
                for(int k=0;k<na;++k)
                {
                    Point q=center+r*leb.get_grid_coor()[k];
                    double w=partition(q,neighbors)*dr*r*r*leb.get_weight()[k];
                    if(std::abs(w)>plan.cut) rings[j].insert(rings[j].end(),{q.x,q.y,q.z,w});
                }
            }
            for(const Row& ring:rings) pts.insert(pts.end(),ring.begin(),ring.end());
        }
        for(int start=0;start<int(pts.size()/4);start+=limit)
        {
            int s=std::min(limit,int(pts.size()/4)-start);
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
                    if(lower<=10.) used[b]=true;
                    if(lower<=aux[g.type[b]][0][0].getRcut()) used_aux[b]=true;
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
            phi.reserve(s*m); psi.reserve(s*p); o.reserve(s*(reverse?2*n:n));
            const std::vector<int>& image_atoms=local?batch_atoms:atoms;
            int image_count=image_atoms.size();
            if(forces) dr.reserve(s+3*image_atoms.size());
            const int mode=forces?-100000-n:reverse?-n:n;
            batch(h,mode,m,p,s,image_count,dq.data,di.data,dt.data,phi.data,psi.data,dx.data,o.data,dr.data,map.data,active,packed.data,false);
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
                #pragma omp parallel
                {
                    Row partition_forces(forces->size());
                    Row dist;
                    Row grad;
                    std::vector<int> selected;
                    #pragma omp for schedule(dynamic,64)
                    for(int l=0;l<s;++l)
                    {
                        const double* t=pts.data()+4*(start+l);
                        Point q(t[0],t[1],t[2]);
                        dist.clear(); selected.clear();
                        double bound=(q-center).norm()+5;
                        for(size_t i=0;i<neighbors.size();++i)
                        {
                            double r=(q-neighbors[i]).norm();
                            if(r<bound) {dist.push_back(r);selected.push_back(i);}
                        }
                        double part=compact_partition(dist,&grad);
                        if(!part) continue;
                        for(size_t i=1;i<dist.size();++i) if(grad[i] && dist[i]>1e-14)
                        {
                            int j=selected[i];
                            int b=owners[j];
                            const Point v=(q-neighbors[j])*(bars[l]*t[3]*grad[i]/(part*dist[i]));
                            const Point separation=neighbors[j]-center;
                            add_image_force(partition_forces,nat,a,b,separation,v);
                        }
                    }
                    #pragma omp critical
                    for(size_t i=0;i<partition_forces.size();++i) (*forces)[i]+=partition_forces[i];
                }
                continue;
            }
        }
    }
    if(!forces && cudaMemcpy(rhs.data(),dr.data,rhs.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("fine grid failed");
    if(local) std::printf("SUPPORT,%d,%lld,%lld\n",rank,selected_columns,total_columns);
    if(local) std::printf("AUX_COVERAGE,%s,%d,%lld,%lld,%lld,%lld\n",
                          forces?"ionic_grid":reverse?"reverse_grid":"grid",rank,
                          selected_aux,total_aux,selected_images,total_images);
    std::printf("RIRS_IO,%s,%d,%.9g,%lld\n",forces?"ionic_grid":reverse?"reverse_grid":"grid",rank,
                grid_seconds()-tic,(long long)(writes()-io_before));
}
}
#endif
