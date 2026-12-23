#ifndef RIRS_TRANSLATIONS_H
#define RIRS_TRANSLATIONS_H

#include "translation_data.h"
#include "grid_plan.h"
#include "sample.h"
#include <limits>
#include <map>

namespace rirs
{
// Basis samples are circulant. Keep the projected density and partition
// weights specific to every site, including ideal sites.
inline void translation_modes(TranslationGrid& grid)
{
    const int count=grid.cells;
    const int nx=grid.nx;
    const int ny=grid.ny;
    const int nz=grid.nz;
    for(int pass=0;pass<2;++pass)
        for(int k=0;k<count;++k)
        {
            const int i=k%nx;
            const int j=k/nx%ny;
            const int l=k/(nx*ny);
            const int minus=(nx-i)%nx+nx*((ny-j)%ny+ny*((nz-l)%nz));
            if(minus<k || (minus!=k)!=bool(pass)) continue;
            if(!pass) ++grid.self_conjugate;
            for(int imaginary=0;imaginary<=pass;++imaginary)
                for(int r=0;r<count;++r)
                {
                    const int dot=i*(r%nx)*ny*nz+j*(r/nx%ny)*nx*nz+l*(r/(nx*ny))*nx*ny;
                    const double phase=2*M_PI*(dot%count)/count;
                    const double value=imaginary ? std::sin(phase) : std::cos(phase);
                    grid.transform.push_back(value);
                    grid.inverse.push_back((1+pass)*value/count);
                }
        }
}

// Infer the repeat count from a one-site species, then verify all channels
// and the complete rectangular translation group before folding any site.
// Off-site centers and columns are integrated at their actual coordinates.
inline bool translation_sites(const Geometry& g,TranslationGrid& grid)
{
    const int nat=g.type.size();
    std::map<int,int> population;
    for(int t:g.type) ++population[t];
    int count=nat;
    for(const std::pair<const int,int>& item:population) count=std::min(count,item.second);
    if(count<2 || nat%count) return false;
    Points centers(nat);
    Point shift;
    for(size_t j=0;j<g.images.size();++j)
    {
        const int atom=g.images[j].first;
        if(g.images[j]==Image{atom,{0,0,0}}) centers[atom]=g.centers[j];
        if(g.images[j]==Image{0,{1,1,1}}) shift=g.centers[j];
    }
    const Point periods=shift-centers[0];
    if(periods.x<=0 || periods.y<=0 || periods.z<=0) return false;
    const double unit=std::cbrt(periods.x*periods.y*periods.z/count);
    const int nx=std::lround(periods.x/unit);
    const int ny=std::lround(periods.y/unit);
    const int nz=std::lround(periods.z/unit);
    if(nx*ny*nz!=count) return false;
    grid.nx=nx;
    grid.ny=ny;
    grid.nz=nz;
    grid.lx=periods.x;
    grid.ly=periods.y;
    grid.lz=periods.z;
    const double hx=periods.x/(2*nx);
    const double hy=periods.y/(2*ny);
    const double hz=periods.z/(2*nz);
    const double roundoff=16*std::numeric_limits<double>::epsilon()*std::max({periods.x,periods.y,periods.z});
    grid.cells=count;
    grid.family.assign(nat,-1);
    grid.cell.assign(nat,-1);
    std::map<std::pair<int,int>,int> families;
    for(int a=0;a<nat;++a)
    {
        const Point c=centers[a];
        const int x=std::lround(c.x/hx);
        const int y=std::lround(c.y/hy);
        const int z=std::lround(c.z/hz);
        const Point site(x*hx,y*hy,z*hz);
        // read_stru.cpp::check_dtau wraps direct coordinates after adding
        // 10000. Recognize that exact representation of a half-cell too.
        const Point wrapped(periods.x*std::fmod(10000.+x/(2.*nx),1.),
                            periods.y*std::fmod(10000.+y/(2.*ny),1.),
                            periods.z*std::fmod(10000.+z/(2.*nz),1.));
        if(((site-c).norm()>roundoff && (wrapped-c).norm()>roundoff) || x<0 || y<0 || z<0 ||
           x>=2*nx || y>=2*ny || z>=2*nz)
        {
            for(int j=g.aux[a];j<g.aux[a+1];++j) grid.aux.defects.push_back(j);
            for(int j=g.ao[a];j<g.ao[a+1];++j) grid.ao.defects.push_back(j);
            continue;
        }
        const int phase=x%2+2*(y%2+2*(z%2));
        const std::pair<int,int> label(g.type[a],phase);
        if(!families.count(label))
        {
            const int next=families.size();
            families.emplace(label,next);
            grid.sublattices.emplace_back();
            Sublattice& family=grid.sublattices.back();
            family.origin={hx*(x%2),hy*(y%2),hz*(z%2)};
            family.sites.resize(count);
            grid.aux.channels+=g.naux(a);
            grid.ao.channels+=g.width(a);
        }
        grid.family[a]=families.at(label);
        grid.cell[a]=x/2+nx*(y/2+ny*(z/2));
        SiteSamples& samples=grid.sublattices[grid.family[a]].sites[grid.cell[a]];
        if(!samples.center.empty()) return false;
        samples.atom=a;
        samples.center={c.x,c.y,c.z};
    }
    if(families.size()*count!=size_t(nat) || count*grid.aux.channels!=g.aux.back() ||
       count*grid.ao.channels!=g.ao.back() || grid.aux.defects.size()*5>size_t(g.aux.back())) return false;
    translation_modes(grid);
    return true;
}

inline int periodic_shells(Row& tables,int begin,int count,int first,bool auxiliary)
{
    const int start=tables.size();
    for(int i=0;i<count;++i,begin+=5)
    {
        if((tables[begin+4]<0)!=auxiliary) continue;
        const double l=tables[begin+2];
        tables.insert(tables.end(),{tables[begin],tables[begin+1],l,tables[begin+3],double(-1-first)});
        first+=2*int(l)+1;
    }
    return start;
}

// Fill vacancies with a virtual column for the convolution only. Its
// real-space adjoint is zero, and its forward result is never scattered.
inline void translation_images(const Geometry& g,TranslationGrid& grid,
                               const std::vector<int>& offsets,const std::vector<int>& counts,
                               const Row& radii,const Row& order,Row& tables,bool auxiliary)
{
    const int ncell=grid.cells;
    const int nat=g.type.size();
    std::vector<int> column(nat);
    std::vector<int> prototype(grid.sublattices.size());
    TranslationBasis& basis=auxiliary ? grid.aux : grid.ao;
    const std::vector<int>& ranges=auxiliary ? g.aux : g.ao;
    basis.index.assign(ranges.back(),-1.);
    basis.images.resize(grid.sublattices.size());
    int first=0;
    for(size_t f=0;f<grid.sublattices.size();++f)
    {
        basis.first.push_back(first);
        prototype[f]=std::find(grid.family.begin(),grid.family.end(),f)-grid.family.begin();
        for(int a=0;a<nat;++a) if(grid.family[a]==int(f))
        {
            const int start=first+grid.cell[a]*basis.channels;
            for(int j=0;j<ranges[a+1]-ranges[a];++j) basis.index[start+j]=ranges[a]+j;
        }
        first+=ranges[prototype[f]+1]-ranges[prototype[f]];
    }
    basis.first.push_back(first);
    int defect=0;
    std::vector<int> lengths(nat);
    for(int a=0;a<nat;++a) if(grid.family[a]<0)
    {
        column[a]=periodic_shells(tables,offsets[a],counts[a],defect,auxiliary);
        lengths[a]=(tables.size()-column[a])/5;
        defect+=ranges[a+1]-ranges[a];
    }
    const int span=std::lround(std::cbrt(g.images.size()/nat));
    const int mid=span/2;
    const double dx=grid.lx/grid.nx;
    const double dy=grid.ly/grid.ny;
    const double dz=grid.lz/grid.nz;
    for(size_t j=0;j<g.images.size();++j)
    {
        const int a=g.images[j].first;
        if(grid.family[a]>=0) continue;
        const Point p=g.centers[j];
        const double radius=radii[a]+10+1e-10;
        if(p.x<-radius || p.x>grid.lx+radius || p.y<-radius || p.y>grid.ly+radius ||
           p.z<-radius || p.z>grid.lz+radius) continue;
        basis.image_atoms.push_back(a);
        basis.defect_images.insert(basis.defect_images.end(),
            {p.x,p.y,p.z,double(column[a]),double(lengths[a]),order[a],radii[a]});
    }
    for(int r=0;r<ncell;++r)
    {
        int start=r*basis.channels;
        for(size_t f=0;f<prototype.size();++f)
        {
            const int a=prototype[f];
            const int base=periodic_shells(tables,offsets[a],counts[a],start,auxiliary);
            const int shells=(tables.size()-base)/5;
            const Row& site=grid.sublattices[f].origin;
            start+=ranges[a+1]-ranges[a];
            for(int x=-mid;x<=mid;++x)
                for(int y=-mid;y<=mid;++y)
                    for(int z=-mid;z<=mid;++z)
                    {
                        const Point p(site[0]+dx*(r%grid.nx)+grid.lx*x,
                                      site[1]+dy*(r/grid.nx%grid.ny)+grid.ly*y,
                                      site[2]+dz*(r/(grid.nx*grid.ny))+grid.lz*z);
                        for(size_t k=0;k<grid.sublattices.size();++k)
                        {
                            const Sublattice& group=grid.sublattices[k];
                            const Point center(group.origin[0],group.origin[1],group.origin[2]);
                            if((p-center).norm()>radii[a]+10+1e-10) continue;
                            basis.images[k].insert(basis.images[k].end(),
                                {p.x,p.y,p.z,double(base),double(shells),order[a],radii[a]});
                        }
                    }
        }
    }
}

template<class Basis, class Aux>
void translation_grid(const Geometry& g,const Basis& basis,const Aux& aux,
                      const std::vector<int>& offsets,const std::vector<int>& counts,
                      Row& tables,const GridPlan& plan,ModuleBase::Lebedev_laikov_grid& leb,
                      TranslationGrid& folded)
{
    const int nat=g.type.size();
    const int nr=plan.nr;
    const int na=plan.na;
    Row radii(nat);
    Row order(nat);
    for(int a=0;a<nat;++a)
    {
        const int t=g.type[a];
        radii[a]=std::max(10.,aux[t][0][0].getRcut());
        order[a]=std::max(basis[t].size(),aux[t].size())-1;
    }
    translation_images(g,folded,offsets,counts,radii,order,tables,true);
    for(int a=0;a<nat;++a)
    {
        radii[a]=10;
        order[a]=basis[g.type[a]].size()-1;
    }
    translation_images(g,folded,offsets,counts,radii,order,tables,false);
    for(int j=0;j<nr;++j)
    {
        const double v=(j+.5)/nr;
        const double u=M_PI*(j+.5)/nr;
        const double r=plan.map==1 ? 10*v*v : 5*(1-std::cos(u));
        for(int k=0;k<na;++k)
        {
            const Point q=r*leb.get_grid_coor()[k];
            folded.offsets.insert(folded.offsets.end(),{q.x,q.y,q.z});
        }
    }
}

inline void translation_site(TranslationGrid& grid,int a,const Row& points)
{
    SiteSamples& site=grid.sublattices[grid.family[a]].sites[grid.cell[a]];
    const Point c(site.center[0],site.center[1],site.center[2]);
    const int n=grid.offsets.size()/3;
    site.weights.assign(n,0.);
    size_t cursor=0;
    for(int i=0;i<n && cursor<points.size();++i)
    {
        const double* q=grid.offsets.data()+3*i;
        const Point delta(q[0],q[1],q[2]);
        const Point p=delta+c;
        if(p.x==points[cursor] && p.y==points[cursor+1] && p.z==points[cursor+2])
        {
            site.weights[i]=points[cursor+3];
            cursor+=4;
        }
    }
    if(cursor!=points.size()) throw std::invalid_argument("inconsistent cached quadrature");
}
}
#endif
