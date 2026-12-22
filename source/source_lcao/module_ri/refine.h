#ifndef RIRS_REFINE_H
#define RIRS_REFINE_H
// Error-free product and TwoSum, with the low parts accumulated separately.
__device__ void compensated(double x,double y,double& sum,double& low){
    const double p=__dmul_rn(x,y);
    const double r=__fma_rn(x,y,-p);
    const double t=__dadd_rn(sum,p);
    const double z=__dsub_rn(t,sum);
    low+=__dadd_rn(__dsub_rn(sum,__dsub_rn(t,z)),__dsub_rn(p,z))+r;
    sum=t;
}
template<bool gram>
__global__ void precise(const double* a,const double* b,const double* tail,
                        double* out,double* low,int n,int k,int m,const double* rhs){
    const int i=blockIdx.x*16+threadIdx.x;
    const int j=blockIdx.y*16+threadIdx.y;
    if(i>=n || j>=m) return;
    double sum=0;
    double err=0;
    for(int l=0;l<k;l++){
        const int u=i+n*l;
        const int v=gram?j+n*l:l+k*j;
        const double y=b[v];
        compensated(a[u],y,sum,err);
        if(!gram) err=__fma_rn(tail[u],y,err);
    }
    const int pos=j*n+i;
    if(gram){
        const double square=__dmul_rn(sum,sum);
        const double correction=__fma_rn(sum,sum,-square)+2*sum*err;
        const double diag=i==j?rhs[i]:0;
        const double hi=__dadd_rn(square,diag);
        out[pos]=hi;
        low[pos]=correction+__dsub_rn(diag,__dsub_rn(hi,square));
    }else out[pos]=__dsub_rn(rhs[pos],sum)-err;
}
__global__ void correction(double* z,double* low,const double* delta,int count){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count) return;
    const double hi=__dadd_rn(z[k],delta[k]);
    const double u=__dsub_rn(hi,z[k]);
    low[k]=__dadd_rn(__dsub_rn(z[k],__dsub_rn(hi,u)),__dsub_rn(delta[k],u));
    z[k]=hi;
}
template<bool overlap>
__global__ void dotGrid(const double* a,const double* b,const double* al,const double* bl,
                        double* y,double* yl,int m,int n,int k,int lda,int ldy){
    const int x=threadIdx.x;
    const int t=threadIdx.y;
    const int i=blockIdx.x*16+x;
    const int j=blockIdx.y*16+t;
    __shared__ double aa[16][17];
    __shared__ double bb[16][17];
    __shared__ double la[16][17];
    __shared__ double lb[16][17];
    double sum=0;
    double err=0;
    for(int l=0;l<k;l+=16){
        const int ai=i+(l+t)*lda;
        const int bi=overlap?j+(l+x)*n:j*k+l+x;
        aa[t][x]=i<m && l+t<k?a[ai]:0;
        bb[t][x]=j<n && l+x<k?b[bi]:0;
        if(!overlap){
            la[t][x]=i<m && l+t<k?al[ai]:0;
            lb[t][x]=j<n && l+x<k?bl[bi]:0;
        }
        __syncthreads();
        for(int r=0;r<16;r++){
            compensated(aa[r][x],bb[t][r],sum,err);
            if(!overlap) err+=aa[r][x]*lb[t][r]+la[r][x]*bb[t][r];
        }
        __syncthreads();
    }
    if(i>=m || j>=n) return;
    const int pos=j*ldy+i;
    if(overlap){
        const double sq=__dmul_rn(sum,sum);
        y[pos]=sq;
        yl[pos]=__fma_rn(sum,sum,-sq)+2*sum*err;
    }else y[pos]=sum+err;
}
void refine(cublasHandle_t h,int n,int m,int count,const double* x,const double* diag,
            const double* factor,double* z,const double* rhs,int adjoint,double* zlow){
    if(!std::getenv("REFINE")) return;
    Buffer hi(size_t(n)*n);
    Buffer lo(size_t(n)*n);
    Buffer res(size_t(n)*count);
    const dim3 threads(16,16);
    const dim3 square((n+15)/16,(n+15)/16);
    const dim3 grid((n+15)/16,(count+15)/16);
    precise<true><<<square,threads>>>(x,x,nullptr,hi.ptr,lo.ptr,n,m,n,diag);
    const double one=1;
    const int r=n*count;
    double norm=0;
    check(cublasDnrm2(h,r,rhs,1,&norm));
    for(int it=0;it<=1;it++){
        precise<false><<<grid,threads>>>(hi.ptr,z,lo.ptr,res.ptr,nullptr,n,n,count,rhs);
        double error=0;
        check(cublasDnrm2(h,r,res.ptr,1,&error));
        printf("REFINE adjoint=%d iter=%d relative=%.14g\n",adjoint,it,error/norm);
        if(it==1) break;
        for(cublasOperation_t op:{CUBLAS_OP_N,CUBLAS_OP_T})
            check(cublasDtrsm(h,CUBLAS_SIDE_LEFT,CUBLAS_FILL_MODE_LOWER,op,CUBLAS_DIAG_NON_UNIT,n,count,&one,factor,n,res.ptr,n));
        if(zlow) correction<<<(r+255)/256,256>>>(z,zlow,res.ptr,r);
        else check(cublasDaxpy(h,r,&one,res.ptr,1,z,1));
    }
}
#endif
