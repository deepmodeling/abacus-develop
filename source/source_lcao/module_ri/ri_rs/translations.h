#ifndef RIRS_TRANSLATIONS_H
#define RIRS_TRANSLATIONS_H

#include <vector>
#include <algorithm>
#include <stdexcept>
#include "sampling.h"
#include <limits>
#include <map>

namespace rirs
{
struct SitePotential;

struct SiteSamples
{
    int atom=-1;
    std::vector<double> center;
    std::vector<double> weights;
};

struct Sublattice
{
    int type=0;
    std::vector<double> origin;
    std::vector<SiteSamples> sites;
    std::vector<int> kept;
};

struct TranslationBasis
{
    int channels=0;
    std::vector<int> first;
    std::vector<int> image_atoms;
    std::vector<double> index;
    std::vector<double> defects;
    std::vector<double> defect_images;
    std::vector<std::vector<double>> images;
};

struct TranslationGrid
{
    int cells=0;
    int self_conjugate=0;
    int nx=0;
    int ny=0;
    int nz=0;
    double lx=0;
    double ly=0;
    double lz=0;
    std::vector<double> transform;
    std::vector<double> inverse;
    TranslationBasis ao;
    TranslationBasis aux;
    std::vector<std::vector<double>> offsets;
    std::vector<Sublattice> sublattices;
    std::vector<int> family;
    std::vector<int> cell;
    std::vector<int> residues;
    const PotentialData* potential=nullptr;
};

// The descriptor tile is reused for each basis. Its two image adjoints
// coexist until the end of the current family, before folding the moments.
struct ImageWorkspace
{
    size_t descriptors = 0;
    size_t gradients = 0;

    ImageWorkspace(const TranslationGrid& grid, bool strain)
    {
        descriptors = std::max(grid.ao.defect_images.size(), grid.aux.defect_images.size());
        for (size_t k = 0; k < grid.sublattices.size(); ++k)
        {
            const size_t ao = grid.ao.images[k].size();
            const size_t aux = grid.aux.images[k].size();
            descriptors = std::max({descriptors, ao, aux});
            if (strain) gradients = std::max(gradients, 3 * (ao / 7 + aux / 7));
        }
    }
};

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
            {
                grid.residues.push_back(k);
                for(int r=0;r<count;++r)
                {
                    const size_t dot=size_t(i)*(r%nx)*ny*nz+size_t(j)*(r/nx%ny)*nx*nz
                                     +size_t(l)*(r/(nx*ny))*nx*ny;
                    const double phase=2*M_PI*(dot%count)/count;
                    const double value=imaginary ? std::sin(phase) : std::cos(phase);
                    grid.transform.push_back(value);
                    grid.inverse.push_back((1+pass)*value/count);
                }
            }
        }
}

inline double anchored_origin(double position, double spacing)
{
    const double remainder = std::fmod(position, spacing);
    const double positive = remainder < 0. ? remainder + spacing : remainder;
    return positive < spacing ? positive : 0.;
}

inline int wrapped_site(long index, int cells)
{
    const long count = 2L * cells;
    const long remainder = index % count;
    return remainder < 0 ? remainder + count : remainder;
}

// Infer the repeat count from a one-site species, then verify all channels
// and the complete rectangular translation group before folding any site.
// Off-site centers and columns are integrated at their actual coordinates.
inline bool translation_sites(const Geometry& g,TranslationGrid& grid,bool anchored)
{
    if (!g.rectangular) return false;
    const int nat=g.type.size();
    std::map<int,int> population;
    for(int t:g.type) ++population[t];
    int count=nat;
    for(const std::pair<const int,int>& item:population) count=std::min(count,item.second);
    if(count<2 || nat%count) return false;
    Points centers(nat);
    for(size_t j=0;j<g.images.size();++j)
    {
        const int atom=g.images[j].first;
        if(g.images[j]==Image{atom,{0,0,0}}) centers[atom]=g.centers[j];
    }
    const Point periods(g.lattice.e11,g.lattice.e22,g.lattice.e33);
    if(periods.x<=0 || periods.y<=0 || periods.z<=0) return false;
    const double unit=std::cbrt(periods.x*periods.y*periods.z/count);
    const int nx=std::lround(periods.x/unit);
    const int ny=std::lround(periods.y/unit);
    const int nz=std::lround(periods.z/unit);
    if(nx<=0 || ny<=0 || nz<=0 || size_t(nx)*ny>size_t(count) || size_t(nx)*ny*nz!=size_t(count))
        return false;
    grid.nx=nx;
    grid.ny=ny;
    grid.nz=nz;
    grid.lx=periods.x;
    grid.ly=periods.y;
    grid.lz=periods.z;
    const double hx=periods.x/(2.*nx);
    const double hy=periods.y/(2.*ny);
    const double hz=periods.z/(2.*nz);
    // A rigid shift moves the origin of every sublattice, including the
    // Fourier descriptors. Only subtract it for identifying lattice sites.
    Point origin;
    if (anchored)
    {
        origin.x=anchored_origin(centers.front().x,hx);
        origin.y=anchored_origin(centers.front().y,hy);
        origin.z=anchored_origin(centers.front().z,hz);
    }
    // Subtracting two wrapped positions can expose one ulp of the 10000
    // used by check_dtau in each coordinate.
    const double ulps=anchored ? 20000. : 16.;
    const double roundoff=ulps*std::numeric_limits<double>::epsilon()*std::max({periods.x,periods.y,periods.z});
    grid.cells=count;
    grid.family.assign(nat,-1);
    grid.cell.assign(nat,-1);
    std::map<std::pair<int,int>,int> families;
    for(int a=0;a<nat;++a)
    {
        const Point c=centers[a];
        const Point relative=c-origin;
        const double ix=relative.x/hx;
        const double iy=relative.y/hy;
        const double iz=relative.z/hz;
        const long ax=std::lround(ix);
        const long ay=std::lround(iy);
        const long az=std::lround(iz);
        const Point site(ax*hx,ay*hy,az*hz);
        const int x=wrapped_site(ax,nx);
        const int y=wrapped_site(ay,ny);
        const int z=wrapped_site(az,nz);
        // read_stru.cpp::check_dtau wraps direct coordinates after adding
        // 10000. Recognize that exact representation of a half-cell too.
        const Point wrapped(periods.x*std::fmod(10000.+x/(2.*nx),1.),
                            periods.y*std::fmod(10000.+y/(2.*ny),1.),
                            periods.z*std::fmod(10000.+z/(2.*nz),1.));
        if((site-relative).norm()>roundoff && (wrapped-relative).norm()>roundoff)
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
            family.type=g.type[a];
            family.origin={origin.x+hx*(x%2),origin.y+hy*(y%2),origin.z+hz*(z%2)};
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
    if(families.size()*count!=size_t(nat) || size_t(count)*grid.aux.channels!=g.aux.back() ||
       size_t(count)*grid.ao.channels!=g.ao.back() || grid.aux.defects.size()*5>size_t(g.aux.back())) return false;
    translation_modes(grid);
    return true;
}

inline size_t periodic_shells(Row& tables,size_t begin,int count,int first,bool auxiliary)
{
    const size_t start=tables.size();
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
                               const std::vector<size_t>& offsets,const std::vector<int>& counts,
                               const Row& radii,const Row& order,Row& tables,bool auxiliary)
{
    const int ncell=grid.cells;
    const int nat=g.type.size();
    std::vector<size_t> column(nat);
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
    const double dx=grid.lx/grid.nx;
    const double dy=grid.ly/grid.ny;
    const double dz=grid.lz/grid.nz;
    for(size_t j=0;j<g.images.size();++j)
    {
        const int a=g.images[j].first;
        if(grid.family[a]>=0) continue;
        const Point p=g.centers[j];
        const double radius=radii[a]+g.grid_radius+1e-10;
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
            const size_t base=periodic_shells(tables,offsets[a],counts[a],start,auxiliary);
            const int shells=(tables.size()-base)/5;
            const Row& site=grid.sublattices[f].origin;
            start+=ranges[a+1]-ranges[a];
            for(int x=-g.extent[0];x<=g.extent[0];++x)
                for(int y=-g.extent[1];y<=g.extent[1];++y)
                    for(int z=-g.extent[2];z<=g.extent[2];++z)
                    {
                        const Point p(site[0]+dx*(r%grid.nx)+grid.lx*x,
                                      site[1]+dy*(r/grid.nx%grid.ny)+grid.ly*y,
                                      site[2]+dz*(r/(grid.nx*grid.ny))+grid.lz*z);
                        for(size_t k=0;k<grid.sublattices.size();++k)
                        {
                            const Sublattice& group=grid.sublattices[k];
                            const Point center(group.origin[0],group.origin[1],group.origin[2]);
                            if((p-center).norm()>radii[a]+g.grid_radius+1e-10) continue;
                            basis.images[k].insert(basis.images[k].end(),
                                {p.x,p.y,p.z,double(base),double(shells),order[a],radii[a]});
                        }
                    }
        }
    }
}

template<class Basis, class Aux>
void translation_grid(const Geometry& g,const Basis& basis,const Aux& aux,
                      const std::vector<size_t>& offsets,const std::vector<int>& counts,
                      Row& tables,TranslationGrid& folded)
{
    const int nat=g.type.size();
    Row radii(nat);
    Row order(nat);
    for(int a=0;a<nat;++a)
    {
        const int t=g.type[a];
        radii[a]=std::max(g.ao_radius[t],g.aux_radius[t]);
        order[a]=std::max(basis[t].size(),aux[t].size())-1;
    }
    translation_images(g,folded,offsets,counts,radii,order,tables,true);
    for(int a=0;a<nat;++a)
    {
        radii[a]=g.ao_radius[g.type[a]];
        order[a]=basis[g.type[a]].size()-1;
    }
    translation_images(g,folded,offsets,counts,radii,order,tables,false);
}

inline void translation_site(TranslationGrid& grid,int a,const Row& points)
{
    Sublattice& group=grid.sublattices[grid.family[a]];
    SiteSamples& site=group.sites[grid.cell[a]];
    const size_t n=grid.offsets[group.type].size()/3;
    site.weights.assign(n,0.);
    if (points.size()%2) throw std::invalid_argument("incomplete cached quadrature");
    for(size_t i=0;i<points.size();i+=2)
    {
        const double index=points[i];
        if (!(index>=0 && index<n && std::floor(index)==index))
            throw std::invalid_argument("invalid cached quadrature index");
        site.weights[size_t(index)]=points[i+1];
    }
}
}
#endif
