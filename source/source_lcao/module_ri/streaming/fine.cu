// Build the CUDA kernel independently and set RIRS_LIB to the resulting library path.
// nvcc -arch=sm_70 -O3 -shared -Xcompiler -fPIC fine.cu -lcublas -o fine.so
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cmath>
#include <stdexcept>
#include "ionic.cuh"

__global__ void sample_grid(const double* points,int s,const double* images,
                            const double* tables,double* phi,double* psi,const double* mapping)
{
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=s) return;
    const double* image=images+blockIdx.y*7;
    const double* q=points+4*k;
    double x=q[0]-image[0],y=q[1]-image[1],z=q[2]-image[2];
    double r=sqrt(x*x+y*y+z*z);
    if(r>=image[6]) return;
    double u=r<1e-9?0:z/r;
    double angle=fabs(x)>1e-9?atan(y/x)+(x<0?M_PI:0):copysign(M_PI/2,y);
    double yl[121],diag=1;
    int top=int(image[5]);
    for(int m=0;m<=top;++m)
    {
        double a=0,b=diag,ratio=1;
        for(int j=1;j<=2*m;++j) ratio/=j;
        double sn,cs;
        sincos(m*angle,&sn,&cs);
        for(int l=m;l<=top;++l)
        {
            int lm=l*l+(m?2*m-1:0);
            double c=b*sqrt((2*l+1)*(m?2.:1.)*ratio/(4*M_PI));
            yl[lm]=c*cs;
            if(m) yl[lm+1]=c*sn;
            double next=((2*l+1)*u*b-(l+m)*a)/(l+1-m);
            a=b; b=next;
            ratio*=double(l+1-m)/(l+1+m);
        }
        diag*=-(2*m+1)*sqrt(fmax(0.,1-u*u));
    }
    const double* tab=tables+int(image[3]);
    for(int i=0;i<int(image[4]);++i,tab+=5)
    {
        if(r>=tab[0]) continue;
        double h=tab[1];
        int j=int(r/h),l=int(tab[2]);
        double t=r/h-j;
        const double* p=tables+int(tab[3])+2*j;
        double f=(1-t)*(1-t)*((1+2*t)*p[0]+h*t*p[1])+t*t*((3-2*t)*p[2]+h*(t-1)*p[3]);
        int offset=int(tab[4]);
        if(mapping && offset>=0)
        {
            offset=int(mapping[offset]);
            if(offset<0) continue;
        }
        double* out=offset<0?psi+(-offset-1)*s:phi+offset*s;
        for(int m=0;m<=2*l;++m) atomicAdd(out+k+m*s,f*yl[l*l+m]);
    }
}
__global__ void square(double* o,const double* q,int n)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n) {int j=i+blockIdx.y*n;o[j]*=o[j]*q[4*blockIdx.y+3];}
}
__global__ void response(double* o,const double* a,const double* q,int n)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n) {int j=i+blockIdx.y*n;o[j]*=a[j]*q[4*blockIdx.y+3];}
}
template<bool scatter>
__global__ void active_columns(double* packed,double* dense,const double* mapping,int n)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    int j=blockIdx.y,k=int(mapping[j]);
    if(scatter) dense[i+n*k]+=packed[i+n*j];
    else packed[i+n*j]=dense[i+n*k];
}
extern "C" void fine_batch(cublasHandle_t handle,int n,int m,int p,int s,int count,
    double* points,double* images,double* tables,double* phi,double* psi,double* x,double* o,double* rhs,
    double* mapping,int active,double* packed,bool occupied)
{
    if(occupied) throw std::invalid_argument("Unexpected occupied-pair mode");
    if(count>0)
    {
        cudaMemset(phi,0,sizeof(double)*s*m);
        cudaMemset(psi,0,sizeof(double)*s*p);
        sample_grid<<<dim3((s+127)/128,count),128>>>(points,s,images,tables,phi,psi,mapping);
    }
    else count=-count; // The caller has already sampled this batch.
    if(n==-1) return;
    bool ionic=n<-100000;
    if(ionic) n+=100000;
    bool reverse=n<0;
    if(reverse) n=-n;
    double *xd=x,*v=x?x+size_t(n)*m:nullptr;
    if(mapping)
    {
        active_columns<false><<<dim3((n+255)/256,active),256>>>(packed,x,mapping+m,n);
        xd=packed;
    }
    const double one=1,zero=0;
    if(cudaGetLastError()!=cudaSuccess ||
       cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,s,active,&one,xd,n,phi,s,&zero,o,n))
        throw std::runtime_error("fine AO sampling");
    if(reverse)
    {
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,s,p,&one,v,n,psi,s,&zero,o+n*s,n))
            throw std::runtime_error("RHS response");
        if(ionic)
        {
            cudaMemset(rhs,0,(s+3*count)*sizeof(double));
            ionic_pairs<<<dim3((n+255)/256,s),256>>>(o,o+n*s,points,n,rhs);
            if(cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,s,active,n,&one,o,n,xd,n,&zero,phi,s) ||
               cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,s,p,n,&one,o+n*s,n,v,n,&zero,psi,s))
                throw std::runtime_error("sample adjoint");
            ionic_sample<<<dim3((s+127)/128,count),128>>>(points,s,images,tables,phi,psi,rhs+s,mapping);
            return;
        }
        response<<<dim3((n+255)/256,s),256>>>(o,o+n*s,points,n);
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,active,s,&one,o,n,phi,s,
                       mapping?&zero:&one,mapping?packed:rhs,n))
            throw std::runtime_error("AO response");
        if(mapping) active_columns<true><<<dim3((n+255)/256,active),256>>>(packed,rhs,mapping+m,n);
        return;
    }
    square<<<dim3((n+255)/256,s),256>>>(o,points,n);
    if(cudaGetLastError()!=cudaSuccess ||
       cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,p,s,&one,o,n,psi,s,&one,rhs,n))
        throw std::runtime_error("fine RHS contraction");
}
