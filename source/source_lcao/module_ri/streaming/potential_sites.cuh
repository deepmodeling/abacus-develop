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
    DeviceTile regular;
    DeviceTile displaced;
    DeviceTile forward;
    DeviceTile sampled;
    DeviceTile bar;

    void initialize(const TranslationGrid& grid,bool strain)
    {
        field.init(grid,strain);
        forward.upload(grid.transform);
        const TranslationBasis& basis=grid.aux;
        for (bool defect:{false,true})
        {
            const std::vector<double>& ids=defect ? basis.defects : basis.index;
            const int cols=defect ? field.offsite.cols : field.ideal.cols;
            std::vector<double> indices(size_t(2)*cols,-1.);
            for (size_t j=0;j<ids.size();++j)
            {
                if (ids[j]<0.) continue;
                indices[2*j]=ids[j];
                indices[2*j+1]=field.field->columns[size_t(6)*size_t(ids[j])+5];
            }
            if (defect) displaced.upload(indices);
            else regular.upload(indices);
        }
    }

    void project(cublasHandle_t h,int ld,double* points,double* psi,int owner,double3 center,
                 std::vector<double>* forces)
    {
        for (FoldedPotential::Panel* p:{&field.ideal,&field.offsite})
        {
            if (!p->b) continue;
            const double* index=p==&field.ideal ? regular.ptr : displaced.ptr;
            const int limit=std::min(1024,INT_MAX/p->cols);
            for (int start=0;start<ld;start+=limit)
            {
                const int s=std::min(limit,ld-start);
                double* tile=points+size_t(4)*start;
                sampled.reserve(size_t(s)*p->cols);
                const dim3 shape=sampling_grid((s+127)/128,p->cols);
                if (!forces)
                {
                    field.project(h,*p,s,tile,-1,forward.ptr,sampled.ptr,0.);
                    site_columns<false><<<shape,128>>>(s,ld,p->cols,index,sampled.ptr,psi+start);
                    continue;
                }
                bar.reserve(size_t(s)*p->cols);
                site_columns<true><<<shape,128>>>(s,ld,p->cols,index,bar.ptr,psi+start);
                for (int axis=0;axis<3;++axis)
                {
                    field.project(h,*p,s,tile,axis,forward.ptr,sampled.ptr,0.);
                    site_response<<<sampling_grid(1,p->cols),128>>>(s,p->cols,index,sampled.ptr,bar.ptr,tile,
                        center,owner,axis,field.force.ptr,field.stress.ptr);
                }
                field.accumulate(h,*p,s,tile,forward.ptr,bar.ptr);
            }
        }
        if (forces)
        {
            double* stress=field.strain ? forces->data()+size_t(3)*field.nat : nullptr;
            field.finish(forces->data(),stress);
            field.force.clear(size_t(3)*field.nat);
            if (stress)
            {
                field.stress.clear(9);
                for (FoldedPotential::Panel* p:{&field.ideal,&field.offsite})
                    if (p->cols) p->adjoint.clear(size_t(2)*field.width*p->cols);
            }
        }
    }
};
}
#endif
