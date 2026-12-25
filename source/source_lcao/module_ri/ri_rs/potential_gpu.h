#ifndef RIRS_POTENTIAL_GPU_H
#define RIRS_POTENTIAL_GPU_H

#include "quadrature_gpu.h"
#include "translations.h"
#include <cub/block/block_reduce.cuh>
#include "potential_modes_gpu.h"
#include <memory>

namespace rirs
{
static __global__ void potential_phases(int s, int count, int stride, const double* waves,
                                 const double* points, double* phases)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    const unsigned int k=sample_column();
    if (i>=s || k>=count) return;
    const double* q=waves+size_t(k)*stride;
    const double* r=points+size_t(i)*4;
    const double dot=q[0]*r[0]+q[1]*r[1]+q[2]*r[2];
    double* out=phases+i+size_t(2)*s*k;
    sincos(dot,out+s,out);
}

static __global__ void potential_columns(int count, int stride, int width, const double* waves,
                                  const double* columns, double* coefficients)
{
    const int k=blockDim.x*blockIdx.x+threadIdx.x;
    const unsigned int j=sample_column();
    if (k>=count || j>=width) return;
    const double* q=waves+size_t(k)*stride;
    const double* c=columns+size_t(j)*6;
    const double angle=q[0]*c[0]+q[1]*c[1]+q[2]*c[2]+c[3];
    double sn;
    double cs;
    sincos(angle,&sn,&cs);
    const double v=c[4]<0. ? 0. : q[3+int(c[4])];
    double* out=coefficients+2*(k+size_t(count)*j);
    out[0]=v*cs;
    out[1]=v*sn;
}

template<int n>
static __device__ void reduce_potential(const double (&values)[n],double* total)
{
    using Reduction=cub::BlockReduce<double,128>;
    __shared__ typename Reduction::TempStorage scratch;
    for (int i=0;i<n;++i)
    {
        const double sum=Reduction(scratch).Sum(values[i]);
        if (!threadIdx.x) atomicAdd(total+i,sum);
        __syncthreads();
    }
}

// For a point A+u, the phase is q.(A-B+u)-l*pi/2. Under strain only
// q.u changes. The phase response to moving A is opposite to that for B.
static __global__ void potential_response(int count,int stride,int width,int channels,
                                   const double* waves,const double* columns,const double* bar,
                                   const double* correction,double* forces,double* stress,int owner)
{
    const unsigned int j=sample_column();
    if (j>=width) return;
    const double* c=columns+size_t(j)*6;
    const int h=int(c[4]);
    if (h<0) return;
    const int b=int(c[5]);
    double gradient[3]={};
    double virial[9]={};
    for (int k=threadIdx.x;k<count;k+=blockDim.x)
    {
        const double* q=waves+size_t(k)*stride;
        const double angle=q[0]*c[0]+q[1]*c[1]+q[2]*c[2]+c[3];
        double sn;
        double cs;
        sincos(angle,&sn,&cs);
        const double* a=bar+2*(k+size_t(count)*j);
        const double phase=(a[0]*sn-a[1]*cs)*q[3+h];
        const double weight=a[0]*cs+a[1]*sn;
        for (int i=0;i<3;++i)
        {
            gradient[i]+=phase*q[i];
            if (!stress) continue;
            virial[4*i]+=weight*q[3+h];
            for (int d=0;d<3;++d)
            {
                virial[3*i+d]+=weight*q[i]*q[3+h+(1+d)*channels];
                if (!(q[0] || q[1] || q[2])) virial[3*i+d]-=weight*correction[(3*i+d)*channels+h];
            }
        }
    }
    reduce_potential(gradient,forces+size_t(3)*b);
    for (int i=0;i<3;++i) gradient[i]=-gradient[i];
    reduce_potential(gradient,forces+size_t(3)*owner);
    if (stress) reduce_potential(virial,stress);
}

static __global__ void offset_response(int s,int count,int stride,const double* waves,const double* phases,
                                const double* adjoint,const double* points,double3 center,double* stress)
{
    const unsigned int k=sample_column();
    if (k>=count) return;
    const double* q=waves+size_t(k)*stride;
    double virial[9]={};
    for (int i=threadIdx.x;i<s;i+=blockDim.x)
    {
        const size_t pos=i+size_t(2)*s*k;
        const double phase=adjoint[pos+s]*phases[pos]-adjoint[pos]*phases[pos+s];
        const double* r=points+size_t(4)*i;
        for (int j=0;j<3;++j)
        {
            virial[3*j]+=q[j]*phase*(r[0]-center.x);
            virial[3*j+1]+=q[j]*phase*(r[1]-center.y);
            virial[3*j+2]+=q[j]*phase*(r[2]-center.z);
        }
    }
    reduce_potential(virial,stress);
}

struct Potential
{
    Buffer waves;
    Buffer columns;
    Buffer correction;
    Buffer phases;
    Buffer coefficients;
    Buffer adjoint;
    Buffer gradient;

    void project(cublasHandle_t h,const PotentialData& field,int s,const double* points,int p,double* psi,
                 int owner,double3 center,std::vector<double>* forces,int nat)
    {
        if (!waves.data)
        {
            waves.load(field.waves);
            columns.load(field.columns);
            correction.load(field.correction);
        }
        const size_t nf=size_t(3)*nat;
        if (forces) gradient.zero(forces->size());
        double* stress=forces && forces->size()>nf ? gradient.data+nf : nullptr;
        double* force=forces ? gradient.data : nullptr;
        apply(h,field,waves.data,correction.data,s,points,p,psi,owner,center,force,stress,0);
        if (forces)
        {
            std::vector<double> host(forces->size());
            if (cudaMemcpy(host.data(),gradient.data,host.size()*sizeof(double),cudaMemcpyDeviceToHost))
                throw std::runtime_error("RI-RS Fourier forces");
            for (size_t i=0;i<host.size();++i) (*forces)[i]+=host[i];
        }
    }

    // A displaced site shares the folded field's waves and accumulators.
    void apply(cublasHandle_t h,const PotentialData& field,const double* data,const double* corrections,
               int s,const double* points,int p,double* psi,int owner,double3 center,double* force,double* stress,
               size_t cached_elements)
    {
        const double one=1.;
        const double zero=0.;
        const int stride=field.stride;
        const size_t length=field.waves.size()/stride;
        const bool build=!cached_elements || !coefficients.data;
        if (cached_elements) coefficients.reserve(cached_elements);
        for (size_t start=0;start<length;start+=1024)
        {
            const int count=std::min<size_t>(1024,length-start);
            const int width=2*count;
            const double* q=data+start*stride;
            phases.reserve(size_t(s)*width);
            if (!cached_elements) coefficients.reserve(size_t(p)*width);
            const size_t offset=cached_elements ? size_t(2)*p*start : 0;
            double* block=coefficients.data+offset;
            potential_phases<<<sampling_grid((s+127)/128,count),128>>>(s,count,stride,q,points,phases.data);
            if (build) potential_columns<<<sampling_grid((count+127)/128,p),128>>>(count,stride,p,q,columns.data,block);
            sampling_check("RI-RS potential samples");
            if (!force)
            {
                if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,s,p,width,&one,phases.data,s,
                                block,width,&one,psi,s))
                    throw std::runtime_error("RI-RS Fourier potential");
                continue;
            }
            adjoint.reserve(size_t(std::max(s,p))*width);
            if (cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,width,p,s,&one,phases.data,s,psi,s,&zero,adjoint.data,width))
                throw std::runtime_error("RI-RS potential adjoint");
            potential_response<<<sampling_grid(1,p),128>>>(count,stride,p,field.channels,q,columns.data,
                adjoint.data,corrections,force,stress,owner);
            if (stress)
            {
                if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,s,width,p,&one,psi,s,block,width,&zero,adjoint.data,s))
                    throw std::runtime_error("RI-RS potential strain");
                offset_response<<<sampling_grid(1,count),128>>>(s,count,stride,q,phases.data,adjoint.data,points,center,stress);
            }
            sampling_check("RI-RS potential response");
        }
    }
};

// A displaced integration site still sees the regular translated basis.
// Evaluate one primitive panel per residue, then scatter physical columns.
// A displaced basis centre has only its unshifted (d=0) column here.
template<bool gather>
static __global__ void site_columns(int s,int ld,int cols,const double* index,double* sampled,double* physical)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    const size_t j=sample_column();
    if (i>=s || j>=cols) return;
    const int col=int(index[2*j]);
    if (gather) sampled[i+size_t(s)*j]=col<0 ? 0. : physical[i+size_t(ld)*col];
    else if (col>=0) physical[i+size_t(ld)*col]+=sampled[i+size_t(s)*j];
}

static __global__ void site_response(int s,int cols,const double* index,const double* gradients,const double* bar,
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
    Buffer regular;
    Buffer displaced;
    Buffer forward;
    Buffer sampled;
    Buffer bar;

    void initialize(const TranslationGrid& grid,bool strain)
    {
        field.init(grid,strain,false);
        forward.load(grid.transform);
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
                displaced.load(indices);
                direct.columns.load(columns);
            }
            else regular.load(indices);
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
                field.project(h,panel,s,tile,-1,forward.data,sampled.data,0.);
                site_columns<false><<<shape,128>>>(s,ld,cols,regular.data,sampled.data,psi+start);
            }
            else
            {
                bar.reserve(size_t(s)*cols);
                site_columns<true><<<shape,128>>>(s,ld,cols,regular.data,bar.data,psi+start);
                for (int axis=0;axis<3;++axis)
                {
                    field.project(h,panel,s,tile,axis,forward.data,sampled.data,0.);
                    site_response<<<sampling_grid(1,cols),128>>>(s,cols,regular.data,sampled.data,bar.data,tile,
                        center,owner,axis,field.force.data,field.stress.data);
                }
                field.accumulate(h,panel,s,tile,forward.data,bar.data);
            }
            if (defects)
            {
                // At a single integration site each defect has exactly one physical column.
                const dim3 block=sampling_grid((s+127)/128,defects);
                if (forces) site_columns<true><<<block,128>>>(s,ld,defects,displaced.data,sampled.data,psi+start);
                else sampled.zero(size_t(s)*defects);
                double* force=forces ? field.force.data : nullptr;
                direct.apply(h,*field.field,field.waves.data,field.correction.data,s,tile,defects,sampled.data,
                             owner,center,force,field.stress.data,cached_elements);
                if (!forces) site_columns<false><<<block,128>>>(s,ld,defects,displaced.data,sampled.data,psi+start);
            }
            sampling_check("RI-RS site projection");
            start+=s;
        }
        if (forces)
        {
            double* stress=field.strain ? forces->data()+size_t(3)*field.nat : nullptr;
            field.finish(forces->data(),stress,true);
            field.force.zero(size_t(3)*field.nat);
            if (stress)
            {
                field.stress.zero(9);
                panel.adjoint.zero(size_t(2)*field.width*panel.cols);
            }
        }
    }
};
} // namespace rirs
#endif
