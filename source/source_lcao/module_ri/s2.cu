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
__global__ void diagonal(double* gram,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) gram[i*(n+1)]+=1e-12;
}
__global__ void convert(Z* fft,double* data,int n,bool back){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    if(back) data[i]=fft[i].x;
    else fft[i]=make_cuDoubleComplex(data[i],0);
}
__global__ void apply(Z* fft,const double* weight,int g,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n){
        fft[i].x*=weight[i%g];
        fft[i].y*=weight[i%g];
    }
}
void fit(cublasHandle_t h,const double* x,const double* f,int m,int p,int dim,int g,double* y){
    const double one=1;
    const double zero=0;
    Buffer gram(size_t(dim)*dim);
    check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,dim,dim,m,&one,x,p,x,p,&zero,gram.ptr,dim));
    squared<<<(dim*dim+255)/256,256>>>(gram.ptr,dim*dim);
    diagonal<<<(dim+255)/256,256>>>(gram.ptr,dim);
    check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,g,dim,m,&one,f,g,x,p,&zero,y,g));
    squared<<<(g*dim+255)/256,256>>>(y,g*dim);
    cusolverDnHandle_t solver;
    check(cusolverDnCreate(&solver));
    int len=0;
    check(cusolverDnDpotrf_bufferSize(solver,CUBLAS_FILL_MODE_LOWER,dim,gram.ptr,dim,&len));
    Buffer work(len);
    Buffer info(1);
    check(cusolverDnDpotrf(solver,CUBLAS_FILL_MODE_LOWER,dim,gram.ptr,dim,work.ptr,len,(int*)info.ptr));
    int status=0;
    check(cudaMemcpy(&status,info.ptr,sizeof(int),cudaMemcpyDeviceToHost));
    if(status) throw std::runtime_error("nonpositive Gram");
    check(cusolverDnDestroy(solver));
    for(cublasOperation_t op : {CUBLAS_OP_T,CUBLAS_OP_N})
        check(cublasDtrsm(h,CUBLAS_SIDE_RIGHT,CUBLAS_FILL_MODE_LOWER,op,CUBLAS_DIAG_NON_UNIT,g,dim,&one,gram.ptr,dim,y,g));
}
}
Arr kernel(const Tile& t){
    const int b=t.grid;
    const int g=b*b*b;
    const int p=t.p;
    const int c=t.coarse;
    const double one=1;
    const double zero=0;
    Handle handle;
    cublasHandle_t h=handle.handle;
    Buffer x(t.x.size());
    Buffer f(t.samples.size());
    check(cudaMemcpy(x.ptr,t.x.data(),t.x.size()*8,cudaMemcpyHostToDevice));
    check(cudaMemcpy(f.ptr,t.samples.data(),t.samples.size()*8,cudaMemcpyHostToDevice));
    Buffer a(size_t(g)*c);
    fit(h,x.ptr,f.ptr,t.m,p,c,g,a.ptr);
    Arr weight(g);
    for(int i=0;i<g;++i){
        double q2=0;
        for(int j=0;j<3;++j){
            double q=0;
            int k=i;
            for(int d=2;d>=0;--d){
                q+=remainder(k%b,double(b))*t.reciprocal[3*d+j];
                k/=b;
            }
            q2+=q*q;
        }
        weight[i]=12.566370614359172*(q2==0?1/.0484:-expm1(-q2/.0484)/q2)*t.volume/g/g;
    }
    Buffer v(g);
    check(cudaMemcpy(v.ptr,weight.data(),g*8,cudaMemcpyHostToDevice));
    const int chunk=64;
    ComplexBuffer fft(g*chunk);
    Buffer va(g*chunk);
    Buffer self(size_t(c)*c);
    int dims[]={b,b,b};
    cufftHandle plan;
    check(cufftPlanMany(&plan,3,dims,nullptr,1,g,nullptr,1,g,CUFFT_Z2Z,chunk));
    for(int j=0;j<c;j+=chunk){
        int cols=std::min(chunk,c-j);
        int n=g*cols;
        double* data=a.ptr+size_t(g)*j;
        convert<<<(n+255)/256,256>>>(fft.ptr,data,n,false);
        check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_FORWARD));
        apply<<<(n+255)/256,256>>>(fft.ptr,v.ptr,g,n);
        check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_INVERSE));
        convert<<<(n+255)/256,256>>>(fft.ptr,va.ptr,n,true);
        // Earlier columns have already been convolved. Fill the lower blocks only.
        check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,c-j,cols,g,&one,data,g,va.ptr,g,&zero,self.ptr+j*(c+1),c));
        check(cudaMemcpy(data,va.ptr,n*8,cudaMemcpyDeviceToDevice));
    }
    check(cufftDestroy(plan));
    Buffer fine(size_t(g)*p);
    fit(h,x.ptr,f.ptr,t.m,p,p,g,fine.ptr);
    Buffer mixed(size_t(c)*p);
    check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,c,p,g,&one,a.ptr,g,fine.ptr,g,&zero,mixed.ptr,c));
    Arr cross(size_t(c)*p);
    Arr aa(size_t(c)*c);
    check(cudaMemcpy(cross.data(),mixed.ptr,cross.size()*8,cudaMemcpyDeviceToHost));
    check(cudaMemcpy(aa.data(),self.ptr,aa.size()*8,cudaMemcpyDeviceToHost));
    Arr result(size_t(p)*p);
    for(int j=0;j<p;++j) for(int i=0;i<p;++i){
        double z=0;
        if(i<c) z+=cross[i+c*j];
        if(j<c) z+=cross[j+c*i];
        if(i<c && j<c) z-=aa[std::max(i,j)+c*std::min(i,j)];
        result[i+p*j]=z;
    }
    return result;
}
}

#include <cstdio>
#include <memory>
#include <sys/statvfs.h>
namespace s2 {
namespace {
__global__ void damping(double* gram,const double* reg,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) gram[i*(n+1)]+=reg[i];
}
#include "refine.h"
void columns(cublasHandle_t h,const Tile& t,const double* f,int atom,bool fine,double* out){
    const int g=t.grid*t.grid*t.grid;
    const int nat=t.ids.size();
    const double one=1;
    const double zero=0;
    std::vector<int> ids;
    Arr reg;
    Arr scaling;
    Arr restore;
    const double lambda=std::getenv("NORMALIZE")?std::atof(std::getenv("NORMALIZE")):0;
    int count=0;
    const bool reverse=std::getenv("REVERSE_NEIGHBORS")!=nullptr;
    for(int k=0;k<nat;k++){
        const int j=(atom+(reverse?nat-k:k))%nat;
        const double w=t.local[13*(atom*nat+j)];
        if(w<=0) continue;
        for(int id:t.ids[j]){
            if(!fine && id>=t.coarse) continue;
            ids.push_back(id);
            double scale=1;
            if(lambda>0){
                double norm=0;
                for(int l=0;l<t.m;l++) norm+=t.x[l*t.p+id]*t.x[l*t.p+id];
                if(norm<=0) throw std::runtime_error("zero Gram diagonal");
                scale=1/norm;
            }
            reg.push_back(lambda>0?lambda:1e-12*(1+(1-w)*(1-w)));
            scaling.push_back(sqrt(w*scale));
            if(!k){
                count++;
                restore.push_back(scale);
            }
        }
    }
    const int n=ids.size();
    Arr host(size_t(n)*t.m);
    for(int i=0;i<t.m;i++) for(int j=0;j<n;j++) host[i*n+j]=scaling[j]*t.x[i*t.p+ids[j]];
    Buffer x(host.size());
    check(cudaMemcpy(x.ptr,host.data(),host.size()*8,cudaMemcpyHostToDevice));
    Buffer coeff(size_t(n)*count);
    check(cudaMemset(coeff.ptr,0,n*count*8));

    check(cudaMemcpy2D(coeff.ptr,(n+1)*8,restore.data(),8,8,count,cudaMemcpyHostToDevice));
    const bool preciseGrid=std::getenv("PRECISE_GRID") && std::getenv("REFINE");
    Buffer low(preciseGrid?size_t(n)*count:1);
    Buffer rhs(size_t(n)*count);
    check(cudaMemcpy(rhs.ptr,coeff.ptr,n*count*8,cudaMemcpyDeviceToDevice));
    {
        Buffer gram(size_t(n)*n);
        Buffer diag(n);
        check(cudaMemcpy(diag.ptr,reg.data(),n*8,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,n,t.m,&one,x.ptr,n,x.ptr,n,&zero,gram.ptr,n));
        squared<<<(n*n+255)/256,256>>>(gram.ptr,n*n);
        damping<<<(n+255)/256,256>>>(gram.ptr,diag.ptr,n);
        cusolverDnHandle_t solver;
        check(cusolverDnCreate(&solver));
        int len=0;
        check(cusolverDnDpotrf_bufferSize(solver,CUBLAS_FILL_MODE_LOWER,n,gram.ptr,n,&len));
        Buffer work(len);
        Buffer info(1);
        check(cusolverDnDpotrf(solver,CUBLAS_FILL_MODE_LOWER,n,gram.ptr,n,work.ptr,len,(int*)info.ptr));
        int status=0;
        check(cudaMemcpy(&status,info.ptr,sizeof(int),cudaMemcpyDeviceToHost));
        if(status) throw std::runtime_error("local Cholesky failed");
        check(cusolverDnDestroy(solver));
        for(cublasOperation_t op:{CUBLAS_OP_N,CUBLAS_OP_T})
            check(cublasDtrsm(h,CUBLAS_SIDE_LEFT,CUBLAS_FILL_MODE_LOWER,op,CUBLAS_DIAG_NON_UNIT,n,count,&one,gram.ptr,n,coeff.ptr,n));
        refine(h,n,t.m,count,x.ptr,diag.ptr,gram.ptr,coeff.ptr,rhs.ptr,0,preciseGrid?low.ptr:nullptr);
    }
    const int block=4096;
    Buffer y(size_t(block)*n);
    Buffer grid(size_t(block)*t.m);
    Buffer yl(preciseGrid?size_t(block)*n:1);
    for(int i=0;i<g;i+=block){
        const int rows=std::min(g-i,block);
        check(cudaMemcpy2D(grid.ptr,block*8,f+i,g*8,rows*8,t.m,cudaMemcpyHostToDevice));
        if(preciseGrid){
            const dim3 threads(16,16);
            const dim3 g1((rows+15)/16,(n+15)/16);
            const dim3 g2((rows+15)/16,(count+15)/16);
            dotGrid<true><<<g1,threads>>>(grid.ptr,x.ptr,nullptr,nullptr,y.ptr,yl.ptr,rows,n,t.m,block,rows);
            dotGrid<false><<<g2,threads>>>(y.ptr,coeff.ptr,yl.ptr,low.ptr,out+i,nullptr,rows,count,n,rows,g);
            continue;
        }
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,t.m,&one,grid.ptr,block,x.ptr,n,&zero,y.ptr,rows));
        squared<<<(rows*n+255)/256,256>>>(y.ptr,rows*n);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,rows,count,n,&one,y.ptr,rows,coeff.ptr,n,&zero,out+i,g));
    }
}
}

std::vector<Panel> localized(const Tile& t){
    const int nat=t.ids.size();
    const int b=t.grid;
    const int g=b*b*b;
    const double one=1;
    const double zero=0;
    const double half=-.5;
    Handle handle;
    cublasHandle_t h=handle.handle;
    struct statvfs fs;
    if(statvfs(".",&fs)!=0 || fs.f_bavail*fs.f_frsize<size_t(g)*t.coarse*8)
        throw std::runtime_error("insufficient node scratch for coarse potentials");
    std::unique_ptr<FILE,decltype(&fclose)> scratch(fopen("coarse.bin","w+bx"),&fclose);
    if(!scratch) throw std::runtime_error("cannot open potential scratch");
    std::remove("coarse.bin");
    std::vector<int> nc(nat);
    int maxc=0;
    int maxp=0;
    for(int i=0;i<nat;i++){
        for(int id:t.ids[i]) if(id<t.coarse) nc[i]++;
        maxc=std::max(maxc,nc[i]);
        maxp=std::max(maxp,int(t.ids[i].size()));
    }
    Buffer a(size_t(g)*maxc);
    Arr host(size_t(g)*maxc);
    {
    Arr weight(g);
    for(int i=0;i<g;++i){
        double q2=0;
        for(int j=0;j<3;++j){
            double q=0;
            int k=i;
            for(int d=2;d>=0;--d){
                q+=remainder(k%b,double(b))*t.reciprocal[3*d+j];
                k/=b;
            }
            q2+=q*q;
        }
        weight[i]=12.566370614359172*(q2==0?1/.0484:-expm1(-q2/.0484)/q2)*t.volume/g/g;
    }
    Buffer v(g);
    check(cudaMemcpy(v.ptr,weight.data(),g*8,cudaMemcpyHostToDevice));
    const int chunk=64;
    ComplexBuffer fft(g*chunk);
    Buffer va(g*chunk);

    int dims[]={b,b,b};
    cufftHandle plan;
    check(cufftPlanMany(&plan,3,dims,nullptr,1,g,nullptr,1,g,CUFFT_Z2Z,chunk));
    for(int i=0;i<nat;i++){
        columns(h,t,t.samples.data(),i,false,a.ptr);
        for(int j=0;j<nc[i];j+=chunk){
            const int n=g*std::min(chunk,nc[i]-j);
            double* data=a.ptr+size_t(g)*j;
            convert<<<(n+255)/256,256>>>(fft.ptr,data,n,false);
            check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_FORWARD));
            apply<<<(n+255)/256,256>>>(fft.ptr,v.ptr,g,n);
            check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_INVERSE));
            convert<<<(n+255)/256,256>>>(fft.ptr,data,n,true);
        }
        const size_t len=size_t(g)*nc[i];
        check(cudaMemcpy(host.data(),a.ptr,len*8,cudaMemcpyDeviceToHost));
        if(fwrite(host.data(),8,len,scratch.get())!=len) throw std::runtime_error("potential write");
    }
    check(cufftDestroy(plan));
    }
    std::vector<Panel> panels(nat);
    const int group=std::min(nat,4);
    Buffer z(size_t(g)*group*maxp);
    Buffer mixed(maxc*group*maxp);
    Arr block(maxc*group*maxp);
    for(int first=0;first<nat;first+=group){
        const int end=std::min(nat,first+group);
        int total=0;
        for(int j=first;j<end;j++){
            panels[j].center=j;
            panels[j].values.reserve(size_t(t.coarse)*t.ids[j].size());
            double* dst=z.ptr+size_t(total)*g;
            columns(h,t,t.samples.data(),j,true,dst);
            columns(h,t,t.samples.data(),j,false,a.ptr);
            check(cublasDaxpy(h,g*nc[j],&half,a.ptr,1,dst,1));
            total+=t.ids[j].size();
        }
        printf("LOCAL first=%d end=%d\n",first,end);
        fflush(stdout);
        rewind(scratch.get());
        for(int i=0;i<nat;i++){
            const size_t len=size_t(g)*nc[i];
            if(fread(host.data(),8,len,scratch.get())!=len) throw std::runtime_error("potential read");
            check(cudaMemcpy(a.ptr,host.data(),len*8,cudaMemcpyHostToDevice));
            check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,total,nc[i],g,&one,z.ptr,g,a.ptr,g,&zero,mixed.ptr,total));
            check(cudaMemcpy(block.data(),mixed.ptr,total*nc[i]*8,cudaMemcpyDeviceToHost));
            int offset=0;
            for(int j=first;j<end;j++){
                const double w=t.pairs.empty()?1.:t.pairs[13*(i*nat+j)];
                Panel& p=panels[j];
                const int n=t.ids[j].size();
                if(w>0){
                    for(int k=0;k<nc[i];k++){
                        p.rows.push_back(t.ids[i][k]);
                        for(int l=0;l<n;l++) p.values.push_back(w*block[k*total+offset+l]);
                    }
                }
                offset+=n;
            }
        }
    }
    return panels;
}

namespace {
__global__ void gather(const double* x,const int* ids,double* a,int p,int n,int m){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<n*m) a[k]=x[p*(k/n)+ids[k%n]];
}
}
void project(const Tile& t,const std::vector<Panel>& panels,const Arr& dm,Arr& result){
    const int m=t.m;
    Handle handle;
    cublasHandle_t h=handle.handle;
    Buffer x(t.x.size());
    Buffer d(dm.size());
    Buffer out(dm.size());
    check(cudaMemcpy(x.ptr,t.x.data(),t.x.size()*8,cudaMemcpyHostToDevice));
    check(cudaMemcpy(d.ptr,dm.data(),dm.size()*8,cudaMemcpyHostToDevice));
    check(cudaMemset(out.ptr,0,dm.size()*8));
    const double one=1;
    const double zero=0;
    for(const Panel& panel:panels){
        const std::vector<int>& ids=t.ids[panel.center];
        const int n=ids.size();
        const int q=panel.rows.size();
        Buffer left(n*m);
        Buffer right(q*m);
        Buffer work(n*m);
        Buffer p(n*q);
        Buffer w(n*q);
        Buffer ind(n+q);
        int* index=reinterpret_cast<int*>(ind.ptr);
        check(cudaMemcpy(index,ids.data(),4*n,cudaMemcpyHostToDevice));
        check(cudaMemcpy(index+n,panel.rows.data(),4*q,cudaMemcpyHostToDevice));
        gather<<<(n*m+255)/256,256>>>(x.ptr,index,left.ptr,t.p,n,m);
        gather<<<(q*m+255)/256,256>>>(x.ptr,index+n,right.ptr,t.p,q,m);
        check(cudaMemcpy(w.ptr,panel.values.data(),8*n*q,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,m,m,&one,left.ptr,n,d.ptr,m,&zero,work.ptr,n));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,q,m,&one,work.ptr,n,right.ptr,q,&zero,p.ptr,n));
        product<<<(n*q+255)/256,256>>>(p.ptr,w.ptr,n*q);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,m,q,&one,p.ptr,n,right.ptr,q,&zero,work.ptr,n));
        check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,m,m,n,&one,left.ptr,n,work.ptr,n,&one,out.ptr,m));
    }
    Arr tmp(dm.size());
    check(cudaMemcpy(tmp.data(),out.ptr,dm.size()*8,cudaMemcpyDeviceToHost));
    for(int i=0;i<m;i++) for(int j=0;j<m;j++) result[i*m+j]=tmp[i*m+j]+tmp[j*m+i];
}
}

#include "adjoint.h"
