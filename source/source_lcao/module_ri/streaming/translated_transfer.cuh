#ifndef ABACUS_RIRS_TRANSLATED_TRANSFER_CUH
#define ABACUS_RIRS_TRANSLATED_TRANSFER_CUH
#include "translated_transfer.h"

namespace rirs
{
__global__ void site_auxiliary(int s,int p,int parts,int defects,const double* columns,
                                const double* ideal,const double* displaced,double* y)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    const int j=sample_column();
    if (i>=s || j>=p) return;
    const int col=columns[3*j];
    const double* source=col<0 ? displaced : ideal;
    const size_t start=col<0 ? -col-1 : col;
    const size_t panel=col<0 ? defects : p;
    const double re=source[i+s*start];
    const double im=parts==2 ? source[i+s*(start+panel)] : 0.;
    const double x=columns[3*j+1];
    const double z=columns[3*j+2];
    const size_t target=i+size_t(s)*j;
    y[target]=x*re-z*im;
    if (parts==2) y[target+size_t(s)*p]=z*re+x*im;
}

struct SiteTransfer
{
    using Values=TransferSites::Values;
    DeviceTile images;
    DeviceTile phases;
    DeviceTile points;
    DeviceTile displaced;
    DeviceTile columns;
    DeviceTile map;
    DeviceTile packed;
    DeviceTile phi;
    DeviceTile scratch;

    void sample(int s,int p,int parts,double* tables,const Values& descriptor,
                const Values& phase,DeviceTile& out)
    {
        if (!p) return;
        const size_t plane=size_t(s)*p;
        out.clear(plane*parts);
        const int count=dimension(phase.size()/2);
        if (!count) return;
        images.upload(descriptor);
        phases.upload(phase);
        const size_t stride=parts==2 ? plane : 0;
        const dim3 blocks=sampling_grid((size_t(s)+127)/128,count);
        sample_grid<<<blocks,128>>>(points.ptr,s,images.ptr,tables,nullptr,out.ptr,nullptr,count,phases.ptr,stride);
        sampling_check("RI-RS translated auxiliary samples");
    }

    int orbitals(int s,int m,double radius,double* tables,const Values& descriptors)
    {
        Values mapping(m,-1.);
        Values active;
        for (size_t j=0; j<descriptors.size(); j+=10)
        {
            if (descriptors[j+7]>radius) continue;
            active.insert(active.end(),descriptors.begin()+j,descriptors.begin()+j+7);
            const int first=descriptors[j+8];
            const int width=descriptors[j+9];
            if (mapping[first]>=0) continue;
            for (int i=0; i<width; ++i)
            {
                mapping[first+i]=mapping.size()-m;
                mapping.push_back(first+i);
            }
        }
        const int count=dimension(active.size()/7);
        const int ao=dimension(mapping.size()-m);
        if (!ao) return 0;
        map.upload(mapping);
        images.upload(active);
        phi.clear(size_t(s)*ao);
        const dim3 blocks=sampling_grid((size_t(s)+127)/128,count);
        sample_grid<<<blocks,128>>>(points.ptr,s,images.ptr,tables,phi.ptr,nullptr,map.ptr,count,nullptr,0);
        sampling_check("RI-RS translated orbital samples");
        return ao;
    }
};

// Sample the periodic auxiliary columns at a single origin per sublattice.
// All sites keep their own AO samples, partition weights and displaced columns.
extern "C" void translated_transfers(TransferBatch* batches,int nq,cublasHandle_t h,int n,const TranslationGrid& grid,
                                     const TransferSites& sites,double* tables,bool reverse,
                                     TransferProfile& counters,bool profile)
{
    using Values=TransferSites::Values;
    const int p=batches[0].aux;
    const int defects=dimension(grid.aux.defects.size());
    std::vector<DeviceTile> ideal(nq);
    size_t scratch=0;
    size_t fields=0;
    for (int k=0; k<nq; ++k)
    {
        const int parts=batches[k].parts;
        scratch+=size_t(p)*parts+size_t(n)*(2+2*parts);
        fields+=size_t(p+defects)*parts;
    }
    fields+=scratch;
    const int limit=std::min<size_t>(2048,std::max<size_t>(1,134217728/fields));
    SiteTransfer op;
    TransferProfile* timing=profile ? &counters : nullptr;
    for (size_t f=0; f<grid.sublattices.size(); ++f)
    {
        const Sublattice& group=grid.sublattices[f];
        const Values& offsets=grid.offsets[group.type];
        for (size_t first=0; first<group.kept.size(); first+=limit)
        {
            const int s=std::min<size_t>(limit,group.kept.size()-first);
            Values samples(size_t(4)*s);
            double radius=0.;
            for (int i=0; i<s; ++i)
            {
                const int index=group.kept[first+i];
                const double* xyz=offsets.data()+3*index;
                double norm=0.;
                for (int d=0; d<3; ++d)
                {
                    samples[4*i+d]=group.origin[d]+xyz[d];
                    norm+=xyz[d]*xyz[d];
                }
                radius=std::max(radius,std::sqrt(norm));
            }
            op.points.upload(samples);
            double stamp=profile ? transfer_time() : 0.;
            op.scratch.reserve(scratch*s);
            double* work=op.scratch.ptr;
            for (int k=0; k<nq; ++k)
            {
                const int parts=batches[k].parts;
                op.sample(s,p,parts,tables,grid.aux.images[f],sites.projections[k].phases[f],ideal[k]);
                batches[k].scratch=work;
                work+=size_t(s)*(size_t(p)*parts+size_t(n)*(2+2*parts));
            }
            if (profile) measure(counters.psi,stamp);
            for (int r=0; r<grid.cells; ++r)
            {
                const SiteSamples& site=group.sites[r];
                if (site.atom<0) continue;
                bool kept=false;
                for (int i=0; i<s; ++i)
                {
                    const int index=group.kept[first+i];
                    for (int d=0; d<3; ++d) samples[4*i+d]=site.center[d]+offsets[3*index+d];
                    samples[4*i+3]=site.weights[index];
                    if (site.weights[index]) kept=true;
                }
                if (!kept) continue;
                op.points.upload(samples);
                if (profile) stamp=transfer_time();
                const int ao=op.orbitals(s,sites.ao,radius,tables,sites.orbitals[site.atom]);
                if (!ao) continue;
                if (profile) measure(counters.phi,stamp);
                const dim3 shape=sampling_grid((size_t(s)+255)/256,p);
                for (int k=0; k<nq; ++k)
                {
                    const int parts=batches[k].parts;
                    const TransferSites::Projection& projection=sites.projections[k];
                    op.sample(s,defects,parts,tables,grid.aux.defect_images,projection.defect_phases,op.displaced);
                    op.columns.upload(projection.columns[r]);
                    site_auxiliary<<<shape,256>>>(s,p,parts,defects,op.columns.ptr,ideal[k].ptr,
                                                  op.displaced.ptr,batches[k].scratch);
                }
                if (profile) measure(counters.psi,stamp);
                ++counters.blocks;
                op.packed.reserve(size_t(n)*ao);
                transfer_batch_v3(batches,nq,h,n,s,0,sites.ao,op.points.ptr,nullptr,tables,op.phi.ptr,nullptr,
                                  nullptr,op.map.ptr,ao,op.packed.ptr,reverse,false,nullptr,timing);
            }
        }
    }
    sampling_check("RI-RS translated transfer");
}
}
#endif
