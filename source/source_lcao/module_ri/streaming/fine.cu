// Build the CUDA kernel independently and set RIRS_LIB to the resulting library path.
// nvcc -arch=sm_70 -O3 -shared -Xcompiler -fPIC fine.cu -lcublas -o fine.so
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cmath>
#include <stdexcept>
#include "matrix_extent.h"
#include "fourier_blocks.cuh"
#include "translation_data.h"
#include <algorithm>
#include <thrust/device_vector.h>

#include "sampling_grid.h"

// The last z slice may contain inactive columns.
__device__ inline unsigned int sample_column()
{
    return blockIdx.y + blockIdx.z * gridDim.y;
}

__global__ void sample_grid(const double* points,int s,const double* images,
                            const double* tables,double* phi,double* psi,const double* mapping,int count,
                            const double* phases,size_t panel)
{
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    const unsigned int column=sample_column();
    if(k>=s || column>=count) return;
    const double* image=images+size_t(column)*7;
    const double* q=points+size_t(4)*k;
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
    const double* tab=tables+size_t(image[3]);
    for(int i=0;i<int(image[4]);++i,tab+=5)
    {
        if(r>=tab[0] || (tab[4]<0 ? !psi : !phi)) continue;
        double h=tab[1];
        int j=int(r/h),l=int(tab[2]);
        double t=r/h-j;
        const double* p=tables+size_t(tab[3])+size_t(2)*j;
        double f=(1-t)*(1-t)*((1+2*t)*p[0]+h*t*p[1])+t*t*((3-2*t)*p[2]+h*(t-1)*p[3]);
        int offset=int(tab[4]);
        if(mapping && offset>=0)
        {
            offset=int(mapping[offset]);
            if(offset<0) continue;
        }
        double* out=offset<0?psi+size_t(-offset-1)*s:phi+size_t(offset)*s;
        for(int m=0;m<=2*l;++m)
        {
            const double value=f*yl[l*l+m];
            double* dst=out+k+size_t(m)*s;
            atomicAdd(dst,phases ? phases[2*column]*value : value);
            if(panel) atomicAdd(dst+panel,phases[2*column+1]*value);
        }
    }
}
__global__ void square(double* o,const double* q,int n)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n) {const size_t j=i+size_t(blockIdx.y)*n;o[j]*=o[j]*q[4*blockIdx.y+3];}
}
__global__ void response(double* o,const double* a,const double* q,int n)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n) {const size_t j=i+size_t(blockIdx.y)*n;o[j]*=a[j]*q[4*blockIdx.y+3];}
}
template<bool scatter>
__global__ void active_columns(double* packed,double* dense,const double* mapping,int n,int columns)
{
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    const unsigned int j=sample_column();
    if(i>=n || j>=columns) return;
    const int k=int(mapping[j]);
    if(k<0)
    {
        if(!scatter) packed[i+size_t(n)*j]=0;
        return;
    }
    if(scatter) dense[i+size_t(n)*k]+=packed[i+size_t(n)*j];
    else packed[i+size_t(n)*j]=dense[i+size_t(n)*k];
}
// Auxiliary projection on the primitive translation group.
namespace rirs
{
// Real DGEMMs implement one complex product per conjugate pair. Transposing
// this same block gives the conjugate product for the reverse integration.
__global__ void pack_modes(const double* modes,double* products,int s,int b,int pairs)
{
    const size_t j=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    const size_t pair=sample_column();
    const size_t plane=size_t(s)*b;
    if(j>=plane || pair>=pairs) return;
    const size_t i=j+j/s*s+pair*4*plane;
    const size_t input=j+pair*2*plane;
    const double re=modes[input];
    const double im=modes[input+plane];
    products[i]=re;
    products[i+s]=-im;
    products[i+2*plane]=im;
    products[i+2*plane+s]=re;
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
        sampling_clear(ptr,count);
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
        if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_T,n,s,p,&one,integral,n,size_t(n)*p,
                                    potential,s,size_t(s)*p,&zero,projection,n,size_t(n)*s,count))
            throw std::runtime_error("periodic adjoint contraction");
    }
    else if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_N,n,p,s,&one,projection,n,size_t(n)*s,
                                     potential,s,size_t(s)*p,&one,integral,n,size_t(n)*p,count))
        throw std::runtime_error("periodic quadrature contraction");
}

inline void sample_potential(const std::vector<double>& images,int width,int s,double* points,
                             double* tables,DeviceTile& image_tile,DeviceTile& psi)
{
    image_tile.upload(images);
    psi.clear(size_t(width)*s);
    const int count=dimension(images.size()/7);
    if (!count) return;
    sample_grid<<<sampling_grid((size_t(s)+127)/128,count),128>>>(points,s,image_tile.ptr,tables,nullptr,psi.ptr,nullptr,count,nullptr,0);
    sampling_check("RI-RS periodic samples");
}
inline void site_points(const TranslationGrid& grid,const Sublattice& group,size_t first,int s,
                        DeviceTile& sample_points,DeviceTile& translated)
{
    std::vector<double> origin(size_t(4)*s);
    std::vector<double> all(size_t(4)*s*grid.cells);
    for(int j=0;j<s;++j)
    {
        const int index=group.kept[first+j];
        const double* offset=grid.offsets[group.type].data()+size_t(3)*index;
        for(int i=0;i<3;++i) origin[4*j+i]=group.origin[i]+offset[i];
        for(int r=0;r<grid.cells;++r)
        {
            const SiteSamples& site=group.sites[r];
            if(site.center.empty()) continue;
            double* q=all.data()+size_t(4)*(j+size_t(s)*r);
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
__global__ void stripe(double* physical,double* ordered,const double* columns,int n,int rows,int count)
{
    const unsigned int j=sample_column();
    if (j>=count) return;
    const int k=columns ? int(columns[j]) : j;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=rows) return;
    if(restore)
    {
        if(k>=0) physical[i+size_t(n)*k]=ordered[i+size_t(rows)*j];
    }
    else ordered[i+size_t(rows)*j]=k<0 ? 0 : physical[i+size_t(n)*k];
}
inline void transform_columns(cublasHandle_t h,int n,int p,int cells,int width,double* y,double* columns,
                              double* fourier,double* source,double* target,bool inverse)
{
    const int channels=p/cells;
    for(int first=0;first<n;)
    {
        const int rows=std::min(width,n-first);
        const dim3 shape=sampling_grid((size_t(rows)+127)/128,p);
        double* gather=inverse ? nullptr : columns;
        double* scatter=inverse ? columns : nullptr;
        stripe<false><<<shape,128>>>(y+first,source,gather,n,rows,p);
        transform(h,rows*channels,cells,source,fourier,target,inverse);
        stripe<true><<<shape,128>>>(y+first,target,scatter,n,rows,p);
        first+=rows;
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
        p=dimension(basis.index.size());
        d=dimension(basis.defects.size());
        columns.upload(basis.index);
        missing.upload(basis.defects);
        defects.reserve(size_t(n)*d);
        if(d) stripe<false><<<sampling_grid((size_t(n)+127)/128,d),128>>>(matrix,defects.ptr,missing.ptr,n,n,d);
        transform_columns(h,n,p,cells,width,matrix,columns.ptr,forward,source,target,false);
    }

    void finish(cublasHandle_t h,int n,int cells,int width,double* inverse,double* source,double* target)
    {
        transform_columns(h,n,p,cells,width,matrix,columns.ptr,inverse,source,target,true);
        if(d) stripe<true><<<sampling_grid((size_t(n)+127)/128,d),128>>>(matrix,defects.ptr,missing.ptr,n,n,d);
    }
};

}
#include "potential_modes.cuh"
namespace rirs
{
struct PeriodicProjection
{
    FoldedPotential field;
    const TranslationBasis* aux=nullptr;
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
        if (&basis==aux)
            field.project(h,field.ideal,s,points.ptr,-1,forward.ptr,psi.ptr,1.);
        transform(h,b*s,cells,psi.ptr,forward.ptr,transformed.ptr,false);
        contract_modes(h,n,s,b,real,modes.ptr,transformed.ptr,y.matrix,transpose);
        if(pairs)
        {
            const size_t offset=size_t(b)*s*real;
            pack_modes<<<sampling_grid((size_t(s)*b+255)/256,pairs),256>>>(transformed.ptr+offset,packed.ptr,s,b,pairs);
            contract_modes(h,n,2*s,2*b,pairs,modes.ptr+size_t(n)*s*real,packed.ptr,y.matrix+size_t(n)*b*real,transpose);
        }
        if(transpose) transform(h,n*s,cells,modes.ptr,inverse.ptr,projection,true);
        if(!y.d) return;
        const int all=s*cells;
        const double one=1;
        sample_potential(basis.defect_images,y.d,all,translated.ptr,tables,images,psi);
        if (&basis==aux)
        {
            const int cols=field.offsite.cols;
            transformed.reserve(size_t(s)*cols);
            field.project(h,field.offsite,s,points.ptr,-1,forward.ptr,transformed.ptr,0.);
            offsite_columns<false><<<sampling_grid((s+127)/128,cols),128>>>(s,cells,y.d,psi.ptr,transformed.ptr);
        }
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

inline int points_per_tile(int n,int p,const TranslationGrid& grid,size_t defects,size_t max_columns,
                           int width,bool reverse,const FoldedPotential& field)
{
    const int cells=grid.cells;
    const ImageWorkspace images(grid,false);
    const size_t fixed=sampling_sum({checked_product(n,defects),size_t(2)*width*p,images.descriptors,
        grid.transform.size(),grid.inverse.size(),grid.ao.index.size(),grid.aux.index.size(),defects});
    const size_t per_point=sampling_sum({checked_product(size_t(reverse ? 3 : 2)*n,cells),max_columns,
        std::max<size_t>(p,field.offsite.cols),size_t(2)*p,4*(size_t(cells)+1),field.scratch()});
    // Bound the aggregate point workspace to 2.5 GiB even on an idle device.
    const size_t capacity=field.field ? (size_t(2560)<<20)/sizeof(double)/per_point : 1024;
    const int cap=std::min<size_t>({1024,size_t(INT_MAX/std::max({n,p,cells})),std::max<size_t>(capacity,1)});
    return sampling_tile_points(fixed,per_point,cap);
}

extern "C" void periodic_integrate(cublasHandle_t h,int n,int m,int p,double* xd,double* rhs,
                                   double* tables,const TranslationGrid& grid,bool reverse)
{
    const int cells=grid.cells;
    const int real=grid.self_conjugate;
    const int width=std::min({n,256,INT_MAX/std::max(m,p)});
    const int aux_count=grid.aux.defects.size();
    const int ao_count=grid.ao.defects.size();
    const size_t defects=aux_count+size_t(reverse ? 2 : 1)*ao_count;
    const int channels=std::max(m,p);
    const size_t max_columns=std::max<size_t>({size_t(channels),size_t(aux_count)*cells,size_t(ao_count)*cells});
    PeriodicProjection op;
    op.field.init(grid,false,true);
    const int limit=points_per_tile(n,channels,grid,defects,max_columns,width,reverse,op.field);
    std::printf("POINT_TILE,%d,%d,%d,%d,%d,%d,%d\n", n, cells, aux_count, width, limit, int(reverse), ao_count);
    const size_t samples=std::max(size_t(n)*limit*cells,size_t(width)*channels);
    op.field.reserve(limit);
    if (grid.potential) op.aux=&grid.aux;
    DeviceTile projection;
    DeviceTile adjoint;
    projection.reserve(samples);
    if(reverse) adjoint.reserve(size_t(n)*limit*cells);
    op.forward.upload(grid.transform);
    op.inverse.upload(grid.inverse);
    op.modes.reserve(samples);
    op.psi.reserve(size_t(limit)*max_columns);
    op.transformed.reserve(size_t(limit)*std::max(channels,op.field.offsite.cols));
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
        for(size_t first=0;first<group.kept.size();first+=limit)
        {
            const int s=std::min<size_t>(limit,group.kept.size()-first);
            site_points(grid,group,first,s,op.points,op.translated);
            op.contract(h,n,s,cells,real,grid.ao,k,tables,density,projection.ptr,true);
            if(reverse) op.contract(h,n,s,cells,real,grid.aux,k,tables,potential,adjoint.ptr,true);
            // Keep the CUDA grid y dimension in range for many translations.
            for(size_t j=0;j<size_t(s)*cells;j+=65535)
            {
                const int count=std::min<size_t>(65535,size_t(s)*cells-j);
                const dim3 tile((size_t(n)+255)/256,count);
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
#include "potential.cuh"
#include "potential_sites.cuh"
inline void sample_batch(int s,int m,int p,int count,double* points,double* images,double* tables,
                         double* phi,double* psi,double* mapping)
{
    sampling_clear(phi,size_t(s)*m);
    sampling_clear(psi,size_t(s)*p);
    if (!count) return;
    sample_grid<<<sampling_grid((size_t(s)+127)/128,count),128>>>(points,s,images,tables,phi,psi,mapping,count,nullptr,0);
    sampling_check("RI-RS basis samples");
}
extern "C" void split_grid_v2(cublasHandle_t h,const rirs::PotentialData& field,int s,int p,int count,
                           double* points,double* images,double* tables,double* phi,double* psi,double* mapping,
                           int m,int owner,const double* center,std::vector<double>* forces,int nat,
                           const rirs::TranslationGrid& grid,std::shared_ptr<rirs::SitePotential>& sites)
{
    if (!s) return;
    if (count<0) throw std::invalid_argument("RI-RS negative image count");
    if (!forces) sample_batch(s,m,p,count,points,images,tables,phi,psi,mapping);
    const double3 origin=make_double3(center[0],center[1],center[2]);
    if (grid.potential)
    {
        if (!sites)
        {
            sites=std::make_shared<rirs::SitePotential>();
            const bool strain=!field.correction.empty();
            sites->initialize(grid,strain);
        }
        sites->project(h,s,points,psi,owner,origin,forces);
        return;
    }
    if (!sites) sites=std::make_shared<rirs::SitePotential>();
    sites->direct.project(h,field,s,points,p,psi,owner,origin,forces,nat);
}
extern "C" void fine_batch_v2(cublasHandle_t handle,int n,int m,int p,int s,int count,
    double* points,double* images,double* tables,double* phi,double* psi,double* x,double* o,double* rhs,
    double* mapping,int active,double* packed,bool reverse,bool ionic)
{
    if (!s || !n) return;
    if (count==INT_MIN) throw std::invalid_argument("RI-RS invalid cached image count");
    if(count>0) sample_batch(s,m,p,count,points,images,tables,phi,psi,mapping);
    else count=-count; // The caller has already sampled this batch.
    double* xd=x;
    double* v=reverse?x+size_t(n)*m:nullptr;
    if(mapping)
    {
        active_columns<false><<<sampling_grid((size_t(n)+255)/256,active),256>>>(packed,x,mapping+m,n,active);
        xd=packed;
    }
    const double one=1,zero=0;
    if(cudaGetLastError()!=cudaSuccess ||
       cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,s,active,&one,xd,n,phi,s,&zero,o,n))
        throw std::runtime_error("fine AO sampling");
    if(reverse)
    {
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,s,p,&one,v,n,psi,s,&zero,o+size_t(n)*s,n))
            throw std::runtime_error("RHS response");
        if(ionic)
        {
            sampling_clear(rhs,s+size_t(3)*count);
            ionic_pairs<<<dim3((size_t(n)+255)/256,s),256>>>(o,o+size_t(n)*s,points,n,rhs);
            sampling_check("RI-RS ionic pairs");
            if(cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,s,active,n,&one,o,n,xd,n,&zero,phi,s) ||
               cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,s,p,n,&one,o+size_t(n)*s,n,v,n,&zero,psi,s))
                throw std::runtime_error("sample adjoint");
            if (count) ionic_sample<false,false><<<sampling_grid((size_t(s)+127)/128,count),128>>>(points,s,images,tables,phi,psi,rhs+s,mapping,1,s,count);
            sampling_check("RI-RS ionic samples");
            return;
        }
        response<<<dim3((size_t(n)+255)/256,s),256>>>(o,o+size_t(n)*s,points,n);
        sampling_check("RI-RS response");
        if(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,active,s,&one,o,n,phi,s,
                       mapping?&zero:&one,mapping?packed:rhs,n))
            throw std::runtime_error("AO response");
        if(mapping) active_columns<true><<<sampling_grid((size_t(n)+255)/256,active),256>>>(packed,rhs,mapping+m,n,active);
        sampling_check("RI-RS active columns");
        return;
    }
    square<<<dim3((size_t(n)+255)/256,s),256>>>(o,points,n);
    if(cudaGetLastError()!=cudaSuccess ||
       cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,p,s,&one,o,n,psi,s,&one,rhs,n))
        throw std::runtime_error("fine RHS contraction");
}
#include "transfer_batch.cuh"
#include "translated_transfer.cuh"
#include "bloch_sparse.cuh"
#include "linear_quad.cuh"
