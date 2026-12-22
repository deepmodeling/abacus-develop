#ifndef S2_PULLBACK_H
#define S2_PULLBACK_H
__global__ void gramBar(double* a,const double* b,int n){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<n*n) a[k]*=-2*(b[k]+b[k/n+n*(k%n)]);
}
__global__ void spectral(Z* a,Z* b,double* out,int g,int len){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<len) atomicAdd(out+k%g,.5*(a[k].x*b[k].x+a[k].y*b[k].y)/g);
}
void reverseColumns(cublasHandle_t h,const Tile& t,int atom,const std::vector<int>& ids,
                    const Arr& scaling,int count,double* x,double* coeff,double* q,double* L,
                    Pullback& bar,double* y,double* dy,double* grid,int block){
    const int n=ids.size();
    const int m=t.m;
    const int g=t.grid*t.grid*t.grid;
    const int nat=t.ids.size();
    const double one=1;
    const double zero=0;
    Buffer bx(n*m);
    {
        Buffer a(n*n);
        Buffer b(n*n);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,n,m,&one,x,n,x,n,&zero,a.ptr,n));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,n,count,&one,q,n,coeff,n,&zero,b.ptr,n));
        gramBar<<<(n*n+255)/256,256>>>(a.ptr,b.ptr,n);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,m,n,&one,a.ptr,n,x,n,&zero,bx.ptr,n));
    }
    Buffer col(g*count);
    Buffer bg(block*m);
    for(int i=0;i<g;i+=block){
        const int rows=std::min(block,g-i);
        check(cudaMemcpy2D(grid,block*8,t.samples.data()+i,g*8,rows*8,m,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,m,&one,grid,block,x,n,&zero,y,rows));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,count,&one,L+i,g,coeff,n,&zero,dy,rows));
        diffY<<<(rows*n+255)/256,256>>>(y,dy,rows*n);
        check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,n,m,rows,&one,dy,rows,grid,block,&one,bx.ptr,n));
        check(cudaMemcpy2D(bg.ptr,block*8,bar.grid.data()+i,g*8,rows*8,m,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,rows,m,n,&one,dy,rows,x,n,&one,bg.ptr,block));
        check(cudaMemcpy2D(bar.grid.data()+i,g*8,bg.ptr,block*8,rows*8,m,cudaMemcpyDeviceToHost));
        squared<<<(rows*n+255)/256,256>>>(y,rows*n);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,rows,count,n,&one,y,rows,coeff,n,&zero,col.ptr+i,g));
    }
    const int chunk=32;
    ComplexBuffer a(g*chunk);
    ComplexBuffer b(g*chunk);
    Buffer spectrum(g);
    check(cudaMemset(spectrum.ptr,0,8*g));
    int dims[]={t.grid,t.grid,t.grid};
    cufftHandle plan;
    check(cufftPlanMany(&plan,3,dims,nullptr,1,g,nullptr,1,g,CUFFT_Z2Z,chunk));
    for(int j=0;j<count;j+=chunk){
        const int len=g*std::min(chunk,count-j);
        convert<<<(len+255)/256,256>>>(a.ptr,col.ptr+j*g,len,false);
        convert<<<(len+255)/256,256>>>(b.ptr,L+j*g,len,false);
        check(cufftExecZ2Z(plan,a.ptr,a.ptr,CUFFT_FORWARD));
        check(cufftExecZ2Z(plan,b.ptr,b.ptr,CUFFT_FORWARD));
        spectral<<<(len+255)/256,256>>>(a.ptr,b.ptr,spectrum.ptr,g,len);
    }
    check(cufftDestroy(plan));
    Arr spec(g);
    check(cudaMemcpy(spec.data(),spectrum.ptr,g*8,cudaMemcpyDeviceToHost));
    for(int j=0;j<g;j++) bar.spectrum[j]+=spec[j];
    Arr grad(n*m);
    Arr diag(count);
    check(cudaMemcpy(grad.data(),bx.ptr,n*m*8,cudaMemcpyDeviceToHost));
    check(cudaMemcpy2D(diag.data(),8,q,(n+1)*8,8,count,cudaMemcpyDeviceToHost));
    std::vector<int> owner(t.p);
    for(int j=0;j<nat;j++) for(int id:t.ids[j]) owner[id]=j;
    for(int j=0;j<n;j++){
        const int id=ids[j];
        const int other=owner[id];
        const double* w=t.local.data()+13*(atom*nat+other);
        double d=0;
        double norm=0;
        for(int l=0;l<m;l++){
            const double v=t.x[l*t.p+id];
            d+=v*grad[l*n+j];
            norm+=v*v;
        }
        const double dw=.5*d*scaling[j]/w[0];
        for(int k=0;k<3;k++){
            bar.forces[3*other+k]+=dw*w[1+k];
            bar.forces[3*atom+k]-=dw*w[1+k];
        }
        for(int k=0;k<9;k++) bar.stress[k]+=dw*w[4+k];
        const double dn=-d*scaling[j]/norm-(j<count?2*diag[j]/(norm*norm):0);
        for(int l=0;l<m;l++) bar.x[l*t.p+id]+=grad[l*n+j]*scaling[j]+dn*t.x[l*t.p+id];
    }
}
#endif
