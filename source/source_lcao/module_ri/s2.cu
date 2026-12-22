#include "s2_domain.h"
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <stdexcept>
#include <cstddef>

namespace s2 {
namespace {
template<class T> void check(T status)
{
    if (status != 0) throw std::runtime_error("S2 CUDA/cuBLAS failure " + std::to_string(int(status)));
}
__global__ void product(double* p, const double* w, int n)
{
    int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i<n) p[i] *= w[i];
}
struct Buffer {
    double* ptr=nullptr;
    explicit Buffer(size_t n) { check(cudaMalloc(&ptr,n*sizeof(double))); }
    ~Buffer() { cudaFree(ptr); }
};
struct Handle {
    cublasHandle_t handle;
    Handle() { check(cublasCreate(&handle)); }
    ~Handle() { cublasDestroy(handle); }
};
}
// Column-major A(p,m), B(q,n). Replace D(m,n) with A' ((A D B') .* W) B.
void contract(int count,int m,int n,int p,int q,double* d,const double* a,const double* b,const double* w)
{
    Handle h;
    const int mn=m*n, pm=p*m, qn=q*n, pq=p*q, pn=p*n;
    Buffer mem(size_t(count)*(mn+pm+qn+2*pq+pn));
    auto D=mem.ptr, A=D+count*mn, B=A+count*pm, W=B+count*qn, P=W+count*pq, T=P+count*pq;
    auto copy=[&](double* out,const double* in,int size){
        check(cudaMemcpy(out,in,count*size*sizeof(double),cudaMemcpyHostToDevice));
    };
    copy(D,d,mn); copy(A,a,pm); copy(B,b,qn); copy(W,w,pq);
    const double one=1, zero=0;
    auto N=CUBLAS_OP_N, R=CUBLAS_OP_T;
    check(cublasDgemmStridedBatched(h.handle,N,N,p,n,m,&one,A,p,pm,D,m,mn,&zero,T,p,pn,count));
    check(cublasDgemmStridedBatched(h.handle,N,R,p,q,n,&one,T,p,pn,B,q,qn,&zero,P,p,pq,count));
    product<<<(count*pq+255)/256,256>>>(P,W,count*pq);
    check(cudaGetLastError());
    check(cublasDgemmStridedBatched(h.handle,N,N,p,n,q,&one,P,p,pq,B,q,qn,&zero,T,p,pn,count));
    check(cublasDgemmStridedBatched(h.handle,R,N,m,n,p,&one,A,p,pm,T,p,pn,&zero,D,m,mn,count));
    check(cudaMemcpy(d,D,count*mn*sizeof(double),cudaMemcpyDeviceToHost));
}
}
#include <algorithm>
#include <cusolverDn.h>
#include <cufft.h>
namespace s2 {
namespace {
using Z=cuDoubleComplex;
struct ComplexBuffer {
    Z* ptr=nullptr;
    explicit ComplexBuffer(size_t n){check(cudaMalloc(&ptr,n*sizeof(Z)));}
    ~ComplexBuffer(){cudaFree(ptr);}
};
__global__ void squared(double* a,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) a[i]*=a[i];
}
__global__ void extract(const double* data,Z* gram,Z* y,int p,int g,int k,int n,int b){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    int count=(p+g)*p;
    if(i>=count) return;
    int row=i%(p+g);
    int col=i/(p+g);
    Z z=make_cuDoubleComplex(data[i],data[count+i]);
    if(row<p){
        if(row==col) z.x+=1.e-12;
        gram[row+p*col]=z;
    }else{
        int j=row-p;
        int dot=(j/b/b)*(k/n/n)+(j/b%b)*(k/n%n)+(j%b)*(k%n);
        double a=-6.283185307179586*dot/(n*b);
        y[j+g*col]=cuCmul(z,make_cuDoubleComplex(cos(a),sin(a)));
    }
}
__global__ void weight(Z* f,int k,int n,int b,double length,int count){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count) return;
    int j=i;
    double d=0;
    for(int axis=0;axis<3;axis++){
        double q=remainder(j%b+double(k%n)/n,double(b))*6.283185307179586/length;
        d+=q*q;
        j/=b;
        k/=n;
    }
    double dv=length/(b*b);
    double v=sqrt(12.566370614359172*(d==0?1./.0484:-expm1(-d/.0484)/d)*dv*dv*dv);
    f[i].x*=v;
    f[i].y*=v;
}
// A is the coarse interpolant, B the refined one. The leading c rows
// of A^H V B contain the entire mixed form before symmetrisation.
__global__ void combine(const Z* cross,const Z* self,double* w,int c,int p,bool robust){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=p*p) return;
    int a=i%p;
    int b=i/p;
    Z z=make_cuDoubleComplex(0,0);
    if(a<c) z=cross[a+c*b];
    if(b<c) z=cuCadd(z,cuConj(cross[b+c*a]));
    if(robust && a<c && b<c) z=cuCsub(z,self[a+c*b]);
    double scale=robust?1.:.5;
    w[i]=scale*z.x;
    w[i+p*p]=scale*z.y;
}
}
Arr kernel(const Tile& t,int rank,int size,bool robust){
    const int n=t.n;
    const int r=n*n*n;
    const int b=t.grid;
    const int g=b*b*b;
    const int p=t.p;
    const int c=t.coarse;
    const int rows=p+g;
    const int l=rows*p;
    const int m=t.m;
    Handle handle;
    cublasHandle_t h=handle.handle;
    const double one=1;
    const double zero=0;
    const Z alpha=make_cuDoubleComplex(1,0);
    const Z beta=make_cuDoubleComplex(0,0);
    Buffer a(t.samples.size());
    Buffer x(m*p);
    Buffer tensor(size_t(l)*r);
    check(cudaMemcpy(a.ptr,t.samples.data(),t.samples.size()*8,cudaMemcpyHostToDevice));
    // Translate AO columns inside a bounded neighbour box.
    for(int i=0;i<r;i++){
        Arr panel(m*p);
        for(int j=0;j<r;j++){
            int d=0;
            for(int step=1;step<r;step*=n) d+=((j/step%n-i/step%n+n)%n)*step;
            std::copy_n(t.x.data()+d*(m/r)*p,(m/r)*p,panel.data()+j*(m/r)*p);
        }
        check(cudaMemcpy(x.ptr,panel.data(),panel.size()*8,cudaMemcpyHostToDevice));
        double* out=tensor.ptr+size_t(i)*l;
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,p,m,&one,a.ptr,rows,x.ptr,p,&zero,out,rows));
        squared<<<(l+255)/256,256>>>(out,l);
    }
    Buffer phase(t.phase.size());
    check(cudaMemcpy(phase.ptr,t.phase.data(),t.phase.size()*8,cudaMemcpyHostToDevice));
    Buffer data(2*l);
    ComplexBuffer gram(p*p);
    ComplexBuffer y(g*p);
    ComplexBuffer coarse(g*c);
    ComplexBuffer factor(p*p);
    ComplexBuffer cross(c*p);
    ComplexBuffer self(c*c);
    Buffer wk(2*p*p);
    Buffer wr(size_t(p)*p*r);
    check(cudaMemset(wr.ptr,0,size_t(p)*p*r*8));
    cusolverDnHandle_t solver;
    check(cusolverDnCreate(&solver));
    int dims[]={b,b,b};
    for(int k=rank;k<r;k+=size){
        const double* f=phase.ptr+2*k*r;
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,l,2,r,&one,tensor.ptr,l,f,r,&zero,data.ptr,l));
        extract<<<(l+255)/256,256>>>(data.ptr,gram.ptr,y.ptr,p,g,k,n,b);
        check(cudaMemcpy(coarse.ptr,y.ptr,g*c*sizeof(Z),cudaMemcpyDeviceToDevice));
        for(int dim : {c,p}){
            Z* z=dim==c?coarse.ptr:y.ptr;
            check(cudaMemcpy(factor.ptr,gram.ptr,p*p*sizeof(Z),cudaMemcpyDeviceToDevice));
            int len=0;
            check(cusolverDnZpotrf_bufferSize(solver,CUBLAS_FILL_MODE_LOWER,dim,factor.ptr,p,&len));
            ComplexBuffer work(len);
            Buffer info(1);
            check(cusolverDnZpotrf(solver,CUBLAS_FILL_MODE_LOWER,dim,factor.ptr,p,work.ptr,len,(int*)info.ptr));
            int status=0;
            check(cudaMemcpy(&status,info.ptr,sizeof(int),cudaMemcpyDeviceToHost));
            if(status) throw std::runtime_error("nonpositive local Gram");
            check(cublasZtrsm(h,CUBLAS_SIDE_RIGHT,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_C,CUBLAS_DIAG_NON_UNIT,g,dim,&alpha,factor.ptr,p,z,g));
            check(cublasZtrsm(h,CUBLAS_SIDE_RIGHT,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_N,CUBLAS_DIAG_NON_UNIT,g,dim,&alpha,factor.ptr,p,z,g));
            cufftHandle fft;
            check(cufftPlanMany(&fft,3,dims,nullptr,1,g,nullptr,1,g,CUFFT_Z2Z,dim));
            check(cufftExecZ2Z(fft,z,z,CUFFT_FORWARD));
            check(cufftDestroy(fft));
            weight<<<(g*dim+255)/256,256>>>(z,k,n,b,t.length,g*dim);
        }
        check(cublasZgemm(h,CUBLAS_OP_C,CUBLAS_OP_N,c,p,g,&alpha,coarse.ptr,g,y.ptr,g,&beta,cross.ptr,c));
        if(robust) check(cublasZgemm(h,CUBLAS_OP_C,CUBLAS_OP_N,c,c,g,&alpha,coarse.ptr,g,coarse.ptr,g,&beta,self.ptr,c));
        combine<<<(p*p+255)/256,256>>>(cross.ptr,self.ptr,wk.ptr,c,p,robust);
        double scale=1./r;
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,p*p,r,2,&scale,wk.ptr,p*p,f,r,&one,wr.ptr,p*p));
    }
    check(cusolverDnDestroy(solver));
    Arr result(size_t(p)*p*r);
    check(cudaMemcpy(result.data(),wr.ptr,result.size()*8,cudaMemcpyDeviceToHost));
    return result;
}
}
