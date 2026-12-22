#ifndef S2_ADJOINT_H
#define S2_ADJOINT_H
namespace s2 {
namespace {
__global__ void preciseDerivative(const double* x,const double* dx,double* high,double* low,int n,int m){
    const int i=blockIdx.x*16+threadIdx.x;
    const int j=blockIdx.y*16+threadIdx.y;
    if(i>=n || j>=n) return;
    double a=0;
    double da=0;
    double b=0;
    double db=0;
    for(int l=0;l<m;l++){
        const int u=i+l*n;
        const int v=j+l*n;
        compensated(x[u],x[v],a,da);
        compensated(dx[u],x[v],b,db);
        compensated(x[u],dx[v],b,db);
    }
    const double p=__dmul_rn(a,b);
    high[i+j*n]=2*p;
    low[i+j*n]=2*(__fma_rn(a,b,-p)+a*db+b*da);
}
__global__ void diffGram(double* a,double* d,double* dst,int n){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<n*n) dst[k]=2*a[k]*(d[k]+d[k/n+n*(k%n)]);
}
__global__ void diffY(double* y,double* dy,int n){
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<n) dy[k]*=2*y[k];
}
__global__ void dotAdjoint(const double* y,const double* yl,const double* L,
                           double* q,double* tail,int rows,int n,int count,int g){
    const int i=blockIdx.x*16+threadIdx.x;
    const int j=blockIdx.y*16+threadIdx.y;
    if(i>=n || j>=count) return;
    const int pos=j*n+i;
    double sum=q[pos];
    double err=tail[pos];
    for(int l=0;l<rows;l++){
        const double b=L[j*g+l];
        compensated(y[i*rows+l],b,sum,err);
        err+=yl[i*rows+l]*b;
    }
    q[pos]=sum;
    tail[pos]=err;
}
#include "pullback.h"
double dual(cublasHandle_t h,const Tile& t,int atom,bool fine,double* L,Pullback* bar){
    const int g=t.grid*t.grid*t.grid;
    const int nat=t.ids.size();
    const double one=1;
    const double zero=0;
    std::vector<int> ids;
    Arr reg;
    Arr scaling;
    Arr restore;
    Arr dr;
    Arr dsc;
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
            double dot=0;
            for(int l=0;l<t.m;l++) dot+=t.x[l*t.p+id]*t.dx[l*t.p+id];
            const double ds=-2*scale*scale*dot;
            const double dw=t.local[13*(atom*nat+j)+1]*(int(j==8)-int(atom==8));
            dsc.push_back(.5*(dw*scale+w*ds)/scaling.back());
            if(!k){
                dr.push_back(ds);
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
    for(int i=0;i<t.m;i++) for(int j=0;j<n;j++)
        host[i*n+j]=scaling[j]*t.dx[i*t.p+ids[j]]+dsc[j]*t.x[i*t.p+ids[j]];
    Buffer dx(host.size());
    check(cudaMemcpy(dx.ptr,host.data(),host.size()*8,cudaMemcpyHostToDevice));
    Buffer coeff(size_t(n)*count);
    check(cudaMemset(coeff.ptr,0,n*count*8));

    check(cudaMemcpy2D(coeff.ptr,(n+1)*8,restore.data(),8,8,count,cudaMemcpyHostToDevice));
    {
        Buffer gram(size_t(n)*n);
        Buffer diag(n);
        check(cudaMemcpy(diag.ptr,reg.data(),n*8,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,n,t.m,&one,x.ptr,n,x.ptr,n,&zero,gram.ptr,n));
        Buffer dm(size_t(n)*n);
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,n,t.m,&one,dx.ptr,n,x.ptr,n,&zero,dm.ptr,n));
        Buffer dgram(size_t(n)*n);
        diffGram<<<(n*n+255)/256,256>>>(gram.ptr,dm.ptr,dgram.ptr,n);
        squared<<<(n*n+255)/256,256>>>(gram.ptr,n*n);
        damping<<<(n+255)/256,256>>>(gram.ptr,diag.ptr,n);
        Buffer matrix(size_t(n)*n);
        check(cudaMemcpy(matrix.ptr,gram.ptr,size_t(n)*n*8,cudaMemcpyDeviceToDevice));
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

        const int r=n*count;
        Buffer q(r);
        Buffer rhs(r);
        Buffer drhs(r);
        check(cudaMemcpy(rhs.ptr,coeff.ptr,r*8,cudaMemcpyDeviceToDevice));
        check(cudaMemset(drhs.ptr,0,r*8));
        check(cudaMemcpy2D(drhs.ptr,(n+1)*8,dr.data(),8,8,count,cudaMemcpyHostToDevice));
        Buffer u(r);
        check(cudaMemset(q.ptr,0,r*8));
        check(cudaMemset(u.ptr,0,r*8));
        const int block=4096;
        Buffer y(size_t(block)*n);
        Buffer dy(size_t(block)*n);
        const bool exact=std::getenv("PRECISE_ADJOINT")!=nullptr;
        Buffer yl(exact?size_t(block)*n:1);
        Buffer tail(r);
        check(cudaMemset(tail.ptr,0,r*8));
        const dim3 threads(16,16);
        const dim3 shape((n+15)/16,(count+15)/16);
        Buffer grid(size_t(block)*t.m);
        for(int i=0;i<g;i+=block){
            const int rows=std::min(g-i,block);
            check(cudaMemcpy2D(grid.ptr,block*8,t.samples.data()+i,g*8,rows*8,t.m,cudaMemcpyHostToDevice));
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,t.m,&one,grid.ptr,block,x.ptr,n,&zero,y.ptr,rows));
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,t.m,&one,grid.ptr,block,dx.ptr,n,&zero,dy.ptr,rows));
            check(cudaMemcpy2D(grid.ptr,block*8,t.df.data()+i,g*8,rows*8,t.m,cudaMemcpyHostToDevice));
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,rows,n,t.m,&one,grid.ptr,block,x.ptr,n,&one,dy.ptr,rows));
            if(exact) check(cudaMemcpy2D(grid.ptr,block*8,t.samples.data()+i,g*8,rows*8,t.m,cudaMemcpyHostToDevice));
            diffY<<<(rows*n+255)/256,256>>>(y.ptr,dy.ptr,rows*n);
            if(exact){
                const dim3 tile((rows+15)/16,(n+15)/16);
                dotGrid<true><<<tile,threads>>>(grid.ptr,x.ptr,nullptr,nullptr,y.ptr,yl.ptr,rows,n,t.m,block,rows);
                dotAdjoint<<<shape,threads>>>(y.ptr,yl.ptr,L+i,q.ptr,tail.ptr,rows,n,count,g);
            }else{
            squared<<<(rows*n+255)/256,256>>>(y.ptr,rows*n);
            check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,n,count,rows,&one,y.ptr,rows,L+i,g,&one,q.ptr,n));
            }
            check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,n,count,rows,&one,dy.ptr,rows,L+i,g,&one,u.ptr,n));
        }
        const double minus=-1;
        if(exact) check(cublasDaxpy(h,r,&one,tail.ptr,1,q.ptr,1));
        Buffer adj(r);
        check(cudaMemcpy(adj.ptr,q.ptr,r*8,cudaMemcpyDeviceToDevice));
        for(int pass=0;pass<2;pass++){
            double* z=pass?q.ptr:coeff.ptr;
            double* res=pass?adj.ptr:rhs.ptr;
            for(cublasOperation_t op:{CUBLAS_OP_N,CUBLAS_OP_T})
                check(cublasDtrsm(h,CUBLAS_SIDE_LEFT,CUBLAS_FILL_MODE_LOWER,op,CUBLAS_DIAG_NON_UNIT,n,count,&one,gram.ptr,n,z,n));
            refine(h,n,t.m,count,x.ptr,diag.ptr,gram.ptr,z,res,pass,nullptr);
            double scale=0;
            double err=0;
            check(cublasDnrm2(h,r,res,1,&scale));
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,count,n,&minus,matrix.ptr,n,z,n,&one,res,n));
            check(cublasDnrm2(h,r,res,1,&err));
            printf("RES atom=%d fine=%d adjoint=%d relative=%.13g\n",atom,int(fine),pass,err/scale);
        }
        if(bar){
            reverseColumns(h,t,atom,ids,scaling,count,x.ptr,coeff.ptr,q.ptr,L,*bar,y.ptr,dy.ptr,grid.ptr,block);
            return 0;
        }
        if(exact){
            const dim3 square((n+15)/16,(n+15)/16);
            preciseDerivative<<<square,threads>>>(x.ptr,dx.ptr,dgram.ptr,dm.ptr,n,t.m);
            precise<false><<<shape,threads>>>(dgram.ptr,coeff.ptr,dm.ptr,drhs.ptr,nullptr,n,n,count,drhs.ptr);
        }else{
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,count,n,&minus,dgram.ptr,n,coeff.ptr,n,&one,drhs.ptr,n));
        }
        double v=0;
        double z=0;
        check(cublasDdot(h,r,coeff.ptr,1,u.ptr,1,&v));
        check(cublasDdot(h,r,q.ptr,1,drhs.ptr,1,&z));
        return v+z;
    }
}
}

double accumulate(const Tile& t,const Arr& dm,const std::vector<Panel>& panels,Pullback* bar){
    Handle handle;
    cublasHandle_t h=handle.handle;
    const int b=t.grid;
    const int g=b*b*b;
    const int p=t.p;
    const int m=t.m;
    const int c=t.coarse;
    const int nat=t.ids.size();
    const double one=1;
    const double zero=0;
    const double minus=-1;
    const double two=2;
    double total=0;
    Arr density(size_t(p)*c);
    {
        Buffer x(t.x.size());
        Buffer dx(t.dx.size());
        Buffer d(dm.size());
        Buffer z(t.x.size());
        Buffer dz(t.x.size());
        Buffer r(size_t(p)*c);
        Buffer dr(size_t(p)*c);
        check(cudaMemcpy(x.ptr,t.x.data(),t.x.size()*8,cudaMemcpyHostToDevice));
        check(cudaMemcpy(dx.ptr,t.dx.data(),t.dx.size()*8,cudaMemcpyHostToDevice));
        check(cudaMemcpy(d.ptr,dm.data(),dm.size()*8,cudaMemcpyHostToDevice));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,p,m,m,&one,x.ptr,p,d.ptr,m,&zero,z.ptr,p));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,p,m,m,&one,dx.ptr,p,d.ptr,m,&zero,dz.ptr,p));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,p,c,m,&one,z.ptr,p,x.ptr,p,&zero,r.ptr,p));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,p,c,m,&one,dz.ptr,p,x.ptr,p,&zero,dr.ptr,p));
        check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,p,c,m,&one,z.ptr,p,dx.ptr,p,&one,dr.ptr,p));
        Arr grad(density.size());
        check(cudaMemcpy(density.data(),r.ptr,density.size()*8,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(grad.data(),dr.ptr,grad.size()*8,cudaMemcpyDeviceToHost));
        for(const Panel& panel:panels){
            int pos=0;
            for(int i:panel.rows) for(int j:t.ids[panel.center]){
                const int k=i*p+j;
                const double v=4*panel.values[pos++]*density[k];
                if(bar) grad[k]=v;
                else total+=v*grad[k];
            }
        }
        if(bar){
            check(cudaMemcpy(dr.ptr,grad.data(),grad.size()*8,cudaMemcpyHostToDevice));
            check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,p,m,c,&one,dr.ptr,p,z.ptr,p,&zero,dx.ptr,p));
            check(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,c,m,p,&one,dr.ptr,p,z.ptr,p,&one,dx.ptr,p));
            check(cudaMemcpy(bar->x.data(),dx.ptr,bar->x.size()*8,cudaMemcpyDeviceToHost));
        }
        for(double& v:density) v*=v;
    }
    for(size_t i=0;i<t.pairs.size();i+=13)
        if(fabs(t.pairs[i]-1)>1e-12) throw std::runtime_error("Ti diagnostic assumes saturated pair window");
    printf("R_TERM %.14g\n",total);
    std::vector<int> nc(nat);
    int maxp=0;
    for(int i=0;i<nat;i++){
        for(int id:t.ids[i]) if(id<c) nc[i]++;
        maxp=std::max(maxp,int(t.ids[i].size()));
    }
    Buffer a(size_t(g)*maxp);
    Buffer y(size_t(g)*maxp);
    Arr host(size_t(g)*maxp);
    std::unique_ptr<FILE,decltype(&fclose)> file(fopen("adj.bin","w+bx"),&fclose);
    if(!file) throw std::runtime_error("adjoint scratch");
    std::remove("adj.bin");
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


    int dims[]={b,b,b};
    cufftHandle plan;
    check(cufftPlanMany(&plan,3,dims,nullptr,1,g,nullptr,1,g,CUFFT_Z2Z,chunk));
    for(int i=0;i<nat;i++){
        columns(h,t,t.samples.data(),i,false,a.ptr);
        columns(h,t,t.samples.data(),i,true,y.ptr);
        check(cublasDaxpy(h,g*nc[i],&minus,a.ptr,1,y.ptr,1));
        for(int pass=0;pass<2;pass++){
            const int n=pass?t.ids[i].size():nc[i];
            double* buf=pass?y.ptr:a.ptr;
            for(int j=0;j<n;j+=chunk){
                const int len=g*std::min(chunk,n-j);
                double* data=buf+size_t(g)*j;
                convert<<<(len+255)/256,256>>>(fft.ptr,data,len,false);
                check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_FORWARD));
                apply<<<(len+255)/256,256>>>(fft.ptr,v.ptr,g,len);
                check(cufftExecZ2Z(plan,fft.ptr,fft.ptr,CUFFT_INVERSE));
                convert<<<(len+255)/256,256>>>(fft.ptr,data,len,true);
            }
            check(cudaMemcpy(host.data(),buf,size_t(n)*g*8,cudaMemcpyDeviceToHost));
            if(fwrite(host.data(),8,size_t(n)*g,file.get())!=size_t(n)*g) throw std::runtime_error("adjoint storage");
        }
    }
    check(cufftDestroy(plan));
    }

    Buffer weights(size_t(maxp)*maxp);
    Arr block(size_t(maxp)*maxp);
    for(int j=0;j<nat;j++){
        const int nj=t.ids[j].size();
        Buffer second(size_t(g)*nj);
        rewind(file.get());
        for(int i=0;i<nat;i++){
            const int ni=t.ids[i].size();
            for(int pass=0;pass<2;pass++){
                const int rows=pass?ni:nc[i];
                const int cols=pass?nc[j]:nj;
                const size_t len=size_t(g)*rows;
                if(fread(host.data(),8,len,file.get())!=len) throw std::runtime_error("adjoint read");
                check(cudaMemcpy(a.ptr,host.data(),len*8,cudaMemcpyHostToDevice));
                for(int k=0;k<cols;k++) for(int l=0;l<rows;l++){
                    const int u=t.ids[i][l];
                    const int v=t.ids[j][k];
                    block[k*rows+l]=density[pass?p*v+u:p*u+v];
                }
                check(cudaMemcpy(weights.ptr,block.data(),rows*cols*8,cudaMemcpyHostToDevice));
                double* dst=pass?y.ptr:second.ptr;
                const double beta=i?1.:0.;
                check(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,g,cols,rows,&two,a.ptr,g,weights.ptr,rows,&beta,dst,g));
            }
        }
        total+=dual(h,t,j,false,y.ptr,bar);
        total+=dual(h,t,j,true,second.ptr,bar);
        fflush(stdout);
    }
    return total;
}
}
#endif
