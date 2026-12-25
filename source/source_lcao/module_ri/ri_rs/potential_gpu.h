#ifndef RIRS_POTENTIAL_GPU_H
#define RIRS_POTENTIAL_GPU_H

#include "quadrature_gpu.h"
#include "sampling.h"
#include <cub/block/block_reduce.cuh>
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
        apply(h,field,waves.data,correction.data,s,points,p,psi,owner,center,force,stress);
        if (forces)
        {
            std::vector<double> host(forces->size());
            if (cudaMemcpy(host.data(),gradient.data,host.size()*sizeof(double),cudaMemcpyDeviceToHost))
                throw std::runtime_error("RI-RS Fourier forces");
            for (size_t i=0;i<host.size();++i) (*forces)[i]+=host[i];
        }
    }

    void apply(cublasHandle_t h,const PotentialData& field,const double* data,const double* corrections,
               int s,const double* points,int p,double* psi,int owner,double3 center,double* force,double* stress)
    {
        const double one=1.;
        const double zero=0.;
        const int stride=field.stride;
        const size_t length=field.waves.size()/stride;
        for (size_t start=0;start<length;start+=1024)
        {
            const int count=std::min<size_t>(1024,length-start);
            const int width=2*count;
            const double* q=data+start*stride;
            phases.reserve(size_t(s)*width);
            coefficients.reserve(size_t(p)*width);
            double* block=coefficients.data;
            potential_phases<<<sampling_grid((s+127)/128,count),128>>>(s,count,stride,q,points,phases.data);
            potential_columns<<<sampling_grid((count+127)/128,p),128>>>(count,stride,p,q,columns.data,block);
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
} // namespace rirs
#endif
