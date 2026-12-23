// Build the CUDA kernel independently and set RIRS_LIB to the resulting library path.
// nvcc -arch=sm_70 -O3 -shared -Xcompiler -fPIC fine.cu -lcublas -o fine.so
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cmath>
#include <stdexcept>
#include "fourier_blocks.cuh"
#include "translation_data.h"
#include <algorithm>
#include <thrust/device_vector.h>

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
    if(k<0)
    {
        if(!scatter) packed[i+n*j]=0;
        return;
    }
    if(scatter) dense[i+n*k]+=packed[i+n*j];
    else packed[i+n*j]=dense[i+n*k];
}
// Auxiliary projection on the primitive translation group.
namespace rirs
{
// Real DGEMMs implement one complex product per conjugate pair. Transposing
// this same block gives the conjugate product for the reverse integration.
__global__ void pack_modes(const double* modes,double* products,int s,int b)
{
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=s*b) return;
    const int i=j+j/s*s+blockIdx.y*4*s*b;
    const int input=j+blockIdx.y*2*s*b;
    const double re=modes[input];
    const double im=modes[input+s*b];
    products[i]=re;
    products[i+s]=-im;
    products[i+2*s*b]=im;
    products[i+2*s*b+s]=re;
}

struct DeviceTile
{
    thrust::device_vector<double> storage;
    double* ptr=nullptr;

    void reserve(size_t count)
    {
        if(storage.size()<count)
        {
            storage.resize(count);
            ptr=thrust::raw_pointer_cast(storage.data());
        }
    }
    void upload(const std::vector<double>& values)
    {
        reserve(values.size());
        if(!values.empty() && cudaMemcpy(ptr,values.data(),values.size()*sizeof(double),
                                         cudaMemcpyHostToDevice)!=cudaSuccess)
            throw std::runtime_error("periodic sampling upload");
    }
    void clear(size_t count)
    {
        reserve(count);
        if(count && cudaMemset(ptr,0,count*sizeof(double))!=cudaSuccess)
            throw std::runtime_error("periodic sampling initialization");
    }
};

inline void transform(cublasHandle_t h,int rows,int cells,double* x,double* matrix,double* out,bool inverse)
{
    const double one=1;
    const double zero=0;
    const cublasOperation_t op=inverse ? CUBLAS_OP_T : CUBLAS_OP_N;
    if(cublasDgemm(h,CUBLAS_OP_N,op,rows,cells,cells,&one,x,rows,matrix,cells,&zero,out,rows))
        throw std::runtime_error("periodic basis transform");
}

inline void contract_modes(cublasHandle_t h,int n,int s,int p,int count,double* projection,
                           double* potential,double* integral,bool reverse)
{
    if(!count || !p) return;
    const double one=1;
    const double zero=0;
    if(reverse)
    {
        if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_T,n,s,p,&one,integral,n,n*p,
                                    potential,s,s*p,&zero,projection,n,n*s,count))
            throw std::runtime_error("periodic adjoint contraction");
    }
    else if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_N,n,p,s,&one,projection,n,n*s,
                                     potential,s,s*p,&one,integral,n,n*p,count))
        throw std::runtime_error("periodic quadrature contraction");
}


inline void sample_potential(const std::vector<double>& images,int width,int s,double* points,
                             double* tables,DeviceTile& image_tile,DeviceTile& psi)
{
    image_tile.upload(images);
    psi.clear(size_t(width)*s);
    const int count=images.size()/7;
    if (!count) return;
    sample_grid<<<dim3((s+127)/128,count),128>>>(points,s,image_tile.ptr,tables,nullptr,psi.ptr,nullptr);
}

inline void site_points(const TranslationGrid& grid,const Sublattice& group,int first,int s,
                        DeviceTile& sample_points,DeviceTile& translated)
{
    std::vector<double> origin(4*s);
    std::vector<double> all(4*s*grid.cells);
    for(int j=0;j<s;++j)
    {
        const int index=group.kept[first+j];
        const double* offset=grid.offsets[group.type].data()+3*index;
        for(int i=0;i<3;++i) origin[4*j+i]=group.origin[i]+offset[i];
        for(int r=0;r<grid.cells;++r)
        {
            const SiteSamples& site=group.sites[r];
            if(site.center.empty()) continue;
            double* q=all.data()+4*(j+s*r);
            for(int i=0;i<3;++i) q[i]=site.center[i]+offset[i];
            q[3]=site.weights[index];
        }
    }
    sample_points.upload(origin);
    translated.upload(all);
}

// Move a row stripe between arbitrary physical columns and translation order.
// Each stripe touches all columns before overwriting any of them in place.
template<bool restore>
__global__ void stripe(double* physical,double* ordered,const double* columns,int n,int rows)
{
    const int j=blockIdx.y;
    const int k=columns ? int(columns[j]) : j;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=rows) return;
    if(restore)
    {
        if(k>=0) physical[i+size_t(n)*k]=ordered[i+rows*j];
    }
    else ordered[i+rows*j]=k<0 ? 0 : physical[i+size_t(n)*k];
}

inline void transform_columns(cublasHandle_t h,int n,int p,int cells,int width,double* y,double* columns,
                              double* fourier,double* source,double* target,bool inverse)
{
    const int channels=p/cells;
    for(int first=0;first<n;first+=width)
    {
        const int rows=std::min(width,n-first);
        const dim3 shape((rows+127)/128,p);
        double* gather=inverse ? nullptr : columns;
        double* scatter=inverse ? columns : nullptr;
        stripe<false><<<shape,128>>>(y+first,source,gather,n,rows);
        transform(h,rows*channels,cells,source,fourier,target,inverse);
        stripe<true><<<shape,128>>>(y+first,target,scatter,n,rows);
    }
}

// A packed matrix is transformed in place. Off-lattice columns live in
// their original order outside the transform, including their initial values.
struct PackedBasis
{
    double* matrix=nullptr;
    int p=0;
    int d=0;
    DeviceTile columns;
    DeviceTile missing;
    DeviceTile defects;

    void begin(cublasHandle_t h,int n,int cells,int width,const TranslationBasis& basis,
               double* values,double* forward,double* source,double* target)
    {
        matrix=values;
        p=basis.index.size();
        d=basis.defects.size();
        columns.upload(basis.index);
        missing.upload(basis.defects);
        defects.reserve(size_t(n)*d);
        if(d) stripe<false><<<dim3((n+127)/128,d),128>>>(matrix,defects.ptr,missing.ptr,n,n);
        transform_columns(h,n,p,cells,width,matrix,columns.ptr,forward,source,target,false);
    }

    void finish(cublasHandle_t h,int n,int cells,int width,double* inverse,double* source,double* target)
    {
        transform_columns(h,n,p,cells,width,matrix,columns.ptr,inverse,source,target,true);
        if(d) stripe<true><<<dim3((n+127)/128,d),128>>>(matrix,defects.ptr,missing.ptr,n,n);
    }
};

struct PeriodicProjection
{
    DeviceTile forward;
    DeviceTile inverse;
    DeviceTile modes;
    DeviceTile points;
    DeviceTile translated;
    DeviceTile images;
    DeviceTile psi;
    DeviceTile packed;
    DeviceTile transformed;

    // A transpose projects site coefficients onto the quadrature. Its
    // adjoint adds a weighted quadrature back to those same coefficients.
    void contract(cublasHandle_t h,int n,int s,int cells,int real,const TranslationBasis& basis,
                  int family,double* tables,PackedBasis& y,double* projection,bool transpose)
    {
        const int b=basis.channels;
        const int pairs=(cells-real)/2;
        if(!transpose) transform(h,n*s,cells,projection,forward.ptr,modes.ptr,false);
        sample_potential(basis.images[family],y.p,s,points.ptr,tables,images,psi);
        transform(h,b*s,cells,psi.ptr,forward.ptr,transformed.ptr,false);
        contract_modes(h,n,s,b,real,modes.ptr,transformed.ptr,y.matrix,transpose);
        if(pairs)
        {
            const int offset=b*s*real;
            pack_modes<<<dim3((s*b+255)/256,pairs),256>>>(transformed.ptr+offset,packed.ptr,s,b);
            contract_modes(h,n,2*s,2*b,pairs,modes.ptr+n*s*real,packed.ptr,y.matrix+n*b*real,transpose);
        }
        if(transpose) transform(h,n*s,cells,modes.ptr,inverse.ptr,projection,true);
        if(!y.d) return;
        const int all=s*cells;
        const double one=1;
        sample_potential(basis.defect_images,y.d,all,translated.ptr,tables,images,psi);
        if(transpose)
        {
            if(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,all,y.d,&one,y.defects.ptr,n,
                           psi.ptr,all,&one,projection,n))
                throw std::runtime_error("off-site basis projection");
        }
        else if(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,y.d,all,&one,projection,n,
                            psi.ptr,all,&one,y.defects.ptr,n))
            throw std::runtime_error("off-site basis contraction");
    }
};

inline int points_per_tile(int n,int p,int cells,int defects,int max_columns,int width,bool reverse)
{
    const size_t fixed=size_t(n)*defects+size_t(2)*width*p;
    const size_t per_point=size_t(reverse ? 3 : 2)*n*cells+max_columns+3*p+4*(cells+1);
    return sampling_tile_points(fixed,per_point,1024);
}

extern "C" void periodic_integrate(cublasHandle_t h,int n,int m,int p,double* xd,double* rhs,
                                   double* tables,const TranslationGrid& grid,bool reverse)
{
    const int cells=grid.cells;
    const int real=grid.self_conjugate;
    const int width=std::min(n,256);
    const int aux_count=grid.aux.defects.size();
    const int ao_count=grid.ao.defects.size();
    const int defects=aux_count+(reverse ? 2 : 1)*ao_count;
    const int channels=std::max(m,p);
    const int max_columns=std::max({channels,aux_count*cells,ao_count*cells});
    const int limit=points_per_tile(n,channels,cells,defects,max_columns,width,reverse);
    std::printf("POINT_TILE,%d,%d,%d,%d,%d,%d,%d\n", n, cells, aux_count, width, limit, int(reverse), ao_count);
    const size_t samples=std::max(size_t(n)*limit*cells,size_t(width)*channels);
    PeriodicProjection op;
    DeviceTile projection;
    DeviceTile adjoint;
    projection.reserve(samples);
    if(reverse) adjoint.reserve(size_t(n)*limit*cells);
    op.forward.upload(grid.transform);
    op.inverse.upload(grid.inverse);
    op.modes.reserve(samples);
    op.psi.reserve(size_t(limit)*max_columns);
    op.transformed.reserve(size_t(limit)*channels);
    op.packed.reserve(size_t(2)*limit*channels);
    PackedBasis density;
    PackedBasis potential;
    PackedBasis back;
    double* auxiliary=reverse ? xd+size_t(n)*m : rhs;
    density.begin(h,n,cells,width,grid.ao,xd,op.forward.ptr,projection.ptr,op.modes.ptr);
    potential.begin(h,n,cells,width,grid.aux,auxiliary,op.forward.ptr,projection.ptr,op.modes.ptr);
    if(reverse) back.begin(h,n,cells,width,grid.ao,rhs,op.forward.ptr,projection.ptr,op.modes.ptr);
    for(int k=0;k<int(grid.sublattices.size());++k)
    {
        const Sublattice& group=grid.sublattices[k];
        for(int first=0;first<int(group.kept.size());first+=limit)
        {
            const int s=std::min(limit,int(group.kept.size())-first);
            site_points(grid,group,first,s,op.points,op.translated);
            op.contract(h,n,s,cells,real,grid.ao,k,tables,density,projection.ptr,true);
            if(reverse) op.contract(h,n,s,cells,real,grid.aux,k,tables,potential,adjoint.ptr,true);
            // Keep the CUDA grid y dimension in range for many translations.
            for(int j=0;j<s*cells;j+=65535)
            {
                const int count=std::min(65535,s*cells-j);
                const dim3 tile((n+255)/256,count);
                const size_t offset=size_t(j)*n;
                if(reverse) response<<<tile,256>>>(projection.ptr+offset,adjoint.ptr+offset,op.translated.ptr+4*j,n);
                else square<<<tile,256>>>(projection.ptr+offset,op.translated.ptr+4*j,n);
            }
            if(reverse) op.contract(h,n,s,cells,real,grid.ao,k,tables,back,projection.ptr,false);
            else op.contract(h,n,s,cells,real,grid.aux,k,tables,potential,projection.ptr,false);
        }
    }
    PackedBasis& out=reverse ? back : potential;
    out.finish(h,n,cells,width,op.inverse.ptr,projection.ptr,op.modes.ptr);
    if(cudaGetLastError()!=cudaSuccess || cudaDeviceSynchronize()!=cudaSuccess)
        throw std::runtime_error("periodic grid sampling");
}
}

#include "ionic.cuh"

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
    if(n==-1 && !x) return; // A reverse shard can contain just one row.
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
            ionic_sample<false><<<dim3((s+127)/128,count),128>>>(points,s,images,tables,phi,psi,rhs+s,mapping,1,s);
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
