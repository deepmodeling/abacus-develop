#ifndef RIRS_POTENTIAL_SITES_CUH
#define RIRS_POTENTIAL_SITES_CUH

#include <memory>

namespace rirs
{
// A displaced integration site still sees the regular translated basis.
// Evaluate one primitive panel per residue, then scatter physical columns.
// A displaced basis centre has only its unshifted (d=0) column here.
template<bool gather>
__global__ void site_columns(int s,int ld,int cols,const double* index,double* sampled,double* physical)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    const size_t j=sample_column();
    if (i>=s || j>=cols) return;
    const int col=int(index[2*j]);
    if (gather) sampled[i+size_t(s)*j]=col<0 ? 0. : physical[i+size_t(ld)*col];
    else if (col>=0) physical[i+size_t(ld)*col]+=sampled[i+size_t(s)*j];
}

__global__ void site_response(int s,int cols,const double* index,const double* gradients,const double* bar,
                              const double* points,double3 center,int owner,int axis,double* forces,double* stress)
{
    const size_t j=sample_column();
    if (j>=cols || index[2*j]<0.) return;
    const int atom=int(index[2*j+1]);
    double force=0.;
    double virial[3]={};
    for (int i=threadIdx.x;i<s;i+=blockDim.x)
    {
        const size_t pos=i+size_t(s)*j;
        const double a=gradients[pos]*bar[pos];
        force+=a;
        if (stress)
        {
            const double* r=points+4*i;
            virial[0]+=a*(r[0]-center.x);
            virial[1]+=a*(r[1]-center.y);
            virial[2]+=a*(r[2]-center.z);
        }
    }
    using Reduce=cub::BlockReduce<double,128>;
    __shared__ Reduce::TempStorage scratch;
    const double sum=Reduce(scratch).Sum(force);
    if (!threadIdx.x)
    {
        atomicAdd(forces+size_t(3)*atom+axis,sum);
        atomicAdd(forces+size_t(3)*owner+axis,-sum);
    }
    if (stress)
        for (int d=0;d<3;++d)
        {
            __syncthreads();
            const double component=Reduce(scratch).Sum(virial[d]);
            if (!threadIdx.x) atomicAdd(stress+3*axis+d,component);
        }
}

struct SitePotential
{
    FoldedPotential field;
    Potential direct;
    int defects=0;
    int limit=0;
    size_t cached_elements=0;
    DeviceTile regular;
    DeviceTile displaced;
    DeviceTile forward;
    DeviceTile sampled;
    DeviceTile bar;

    void initialize(const TranslationGrid& grid,bool strain)
    {
        field.init(grid,strain,false);
        forward.upload(grid.transform);
        const TranslationBasis& basis=grid.aux;
        defects=dimension(basis.defects.size());
        for (bool defect:{false,true})
        {
            const std::vector<double>& ids=defect ? basis.defects : basis.index;
            std::vector<double> indices(size_t(2)*ids.size(),-1.);
            std::vector<double> columns;
            for (size_t j=0;j<ids.size();++j)
            {
                if (ids[j]<0.) continue;
                indices[2*j]=ids[j];
                const double* c=field.field->columns.data()+size_t(6)*size_t(ids[j]);
                indices[2*j+1]=c[5];
                if (defect) columns.insert(columns.end(),c,c+6);
            }
            if (defect)
            {
                displaced.upload(indices);
                direct.columns.upload(columns);
            }
            else regular.upload(indices);
        }
        const int columns=std::max(field.ideal.cols,defects);
        if (columns<=0) throw std::invalid_argument("RI-RS empty translated potential");
        const size_t length=field.field->waves.size()/field.field->stride;
        const size_t waves=std::min<size_t>(1024,length);
        // Only retain small displaced-column panels, in their original wave-block order.
        const size_t entries=checked_product(size_t(2)*defects,length);
        if (entries<=(size_t(32)<<20)/sizeof(double)) cached_elements=entries;
        const size_t fixed=2*waves*defects+std::max(cached_elements,2*waves*defects);
        const size_t per_point=sampling_sum({field.scratch(),size_t(2)*columns,4*waves});
        const size_t capacity=(size_t(176)<<20)/sizeof(double)/per_point;
        const int cap=std::min<size_t>({1024,size_t(INT_MAX/columns),std::max<size_t>(capacity,1)});
        limit=sampling_tile_points(fixed,per_point,cap);
    }

    void project(cublasHandle_t h,int ld,double* points,double* psi,int owner,double3 center,
                 std::vector<double>* forces)
    {
        FoldedPotential::Panel& panel=field.ideal;
        for (int start=0;start<ld;)
        {
            const int s=std::min(limit,ld-start);
            double* tile=points+size_t(4)*start;
            const int cols=panel.cols;
            sampled.reserve(size_t(s)*std::max(cols,defects));
            const dim3 shape=sampling_grid((s+127)/128,cols);
            if (!forces)
            {
                field.project(h,panel,s,tile,-1,forward.ptr,sampled.ptr,0.);
                site_columns<false><<<shape,128>>>(s,ld,cols,regular.ptr,sampled.ptr,psi+start);
            }
            else
            {
                bar.reserve(size_t(s)*cols);
                site_columns<true><<<shape,128>>>(s,ld,cols,regular.ptr,bar.ptr,psi+start);
                for (int axis=0;axis<3;++axis)
                {
                    field.project(h,panel,s,tile,axis,forward.ptr,sampled.ptr,0.);
                    site_response<<<sampling_grid(1,cols),128>>>(s,cols,regular.ptr,sampled.ptr,bar.ptr,tile,
                        center,owner,axis,field.force.ptr,field.stress.ptr);
                }
                field.accumulate(h,panel,s,tile,forward.ptr,bar.ptr);
            }
            if (defects)
            {
                // At a single integration site each defect has exactly one physical column.
                const dim3 block=sampling_grid((s+127)/128,defects);
                if (forces) site_columns<true><<<block,128>>>(s,ld,defects,displaced.ptr,sampled.ptr,psi+start);
                else sampled.clear(size_t(s)*defects);
                double* force=forces ? field.force.ptr : nullptr;
                direct.apply(h,*field.field,field.waves.ptr,field.correction.ptr,s,tile,defects,sampled.ptr,
                             owner,center,force,field.stress.ptr,cached_elements);
                if (!forces) site_columns<false><<<block,128>>>(s,ld,defects,displaced.ptr,sampled.ptr,psi+start);
            }
            sampling_check("RI-RS site projection");
            start+=s;
        }
        if (forces)
        {
            double* stress=field.strain ? forces->data()+size_t(3)*field.nat : nullptr;
            field.finish(forces->data(),stress,true);
            field.force.clear(size_t(3)*field.nat);
            if (stress)
            {
                field.stress.clear(9);
                panel.adjoint.clear(size_t(2)*field.width*panel.cols);
            }
        }
    }
};
}
#endif
