#ifndef ABACUS_RIRS_TRANSFER_SITES_H
#define ABACUS_RIRS_TRANSFER_SITES_H

#include "bloch.h"
#include "transfer_tile.h"
#include "translated_transfer.h"
#include "translations.h"
#include <dlfcn.h>

namespace rirs
{
inline Row image_phases(const TranslationGrid& grid,const Row& images,const Point& q)
{
    Row phases;
    for (size_t i=0; i<images.size(); i+=7)
    {
        const int x=std::floor(images[i]/grid.lx+1.e-12);
        const int y=std::floor(images[i+1]/grid.ly+1.e-12);
        const int z=std::floor(images[i+2]/grid.lz+1.e-12);
        const CellIndex cell={x,y,z};
        const Complex phase=Mesh::phase(q,cell);
        phases.insert(phases.end(),{phase.real(),phase.imag()});
    }
    return phases;
}

// Relative to grid site t, a column at x is sampled at (x-t) mod cells.
// Crossing a boundary changes its image by +1 in the Bloch projection.
inline Row site_columns(const TranslationGrid& grid,int t,const Point& q)
{
    const int nx=grid.nx;
    const int ny=grid.ny;
    const int nz=grid.nz;
    const int channels=grid.aux.channels;
    Row result(3*grid.aux.index.size());
    for (int x=0; x<grid.cells; ++x)
    {
        const int dx=x%nx-t%nx;
        const int dy=x/nx%ny-t/nx%ny;
        const int dz=x/(nx*ny)-t/(nx*ny);
        const CellIndex wrap={dx<0,dy<0,dz<0};
        const Complex phase=Mesh::phase(q,wrap);
        const int relative=(dx+nx)%nx+nx*((dy+ny)%ny+ny*((dz+nz)%nz));
        for (int j=0; j<channels; ++j)
        {
            const int col=grid.aux.index[x*channels+j];
            if (col<0) continue;
            result[3*col]=relative*channels+j;
            result[3*col+1]=phase.real();
            result[3*col+2]=phase.imag();
        }
    }
    for (size_t j=0; j<grid.aux.defects.size(); ++j)
    {
        const int col=grid.aux.defects[j];
        result[3*col]=-1.-j;
        result[3*col+1]=1.;
    }
    return result;
}

inline void transfer_sites(void* library,cublasHandle_t handle,TransferTile& tile,int rows,
                           const Geometry& g,const TranslationGrid& grid,const Points& shifts,
                           const std::vector<size_t>& offsets,const std::vector<int>& counts,
                           const Row& tables,double* descriptors,bool reverse)
{
    IntegrateSites integrate=reinterpret_cast<IntegrateSites>(dlsym(library,"translated_transfers"));
    if (!integrate) throw std::runtime_error("RI-RS needs translated_transfers in RIRS_LIB");
    TransferSites sites;
    sites.projections.resize(tile.panels.size());
    for (size_t k=0; k<tile.panels.size(); ++k)
    {
        const Point& q=shifts[tile.panels[k].q];
        TransferSites::Projection& projection=sites.projections[k];
        for (const Row& images:grid.aux.images) projection.phases.push_back(image_phases(grid,images,q));
        projection.defect_phases=image_phases(grid,grid.aux.defect_images,q);
        for (int r=0; r<grid.cells; ++r) projection.columns.push_back(site_columns(grid,r,q));
    }
    sites.ao=g.ao.back();
    sites.orbitals.resize(grid.family.size());
    std::vector<int> shells(counts.size());
    std::vector<int> order(counts.size());
    for (size_t a=0; a<counts.size(); ++a)
        for (int j=0; j<counts[a]; ++j)
        {
            const size_t first=offsets[a]+5*j;
            if (tables[first+4]<0) break;
            order[a]=tables[first+2];
            ++shells[a];
        }
    for (const Sublattice& group:grid.sublattices)
        for (const SiteSamples& site:group.sites) if (site.atom>=0)
        {
            Row& orbitals=sites.orbitals[site.atom];
            const Point center(site.center[0],site.center[1],site.center[2]);
            for (size_t j=0; j<g.images.size(); ++j)
            {
                const int a=g.images[j].first;
                const double radius=g.ao_radius[g.type[a]];
                const Point& position=g.centers[j];
                const double lower=(position-center).norm()-radius-1.e-10;
                if (lower>g.grid_radius) continue;
                orbitals.insert(orbitals.end(),{position.x,position.y,position.z,double(offsets[a]),
                    double(shells[a]),double(order[a]),radius,lower,double(g.ao[a]),double(g.width(a))});
            }
        }
    const int nq=dimension(tile.transfers.size());
    const bool profile=tile.profile!=nullptr;
    integrate(tile.transfers.data(),nq,handle,rows,grid,sites,descriptors,reverse,tile.counters,profile);
}
}
#endif
