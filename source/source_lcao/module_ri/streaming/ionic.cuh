#ifndef ABACUS_RIRS_IONIC_CUH
#define ABACUS_RIRS_IONIC_CUH
#include <cub/block/block_reduce.cuh>
// Differentiate the real harmonics as polynomials of x/r,y/r,z/r.
template<bool sample>
__global__ void ionic_sample(const double* points,int s,const double* images,
                             const double* tables,const double* phi,const double* psi,double* result,
                             const double* mapping,int groups,int width)
{
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=s) return;
    const double* image=images+blockIdx.y*7;
    const double* q=points+4*k;
    double x=q[0]-image[0],y=q[1]-image[1],z=q[2]-image[2];
    double r=sqrt(x*x+y*y+z*z);
    if(r>=image[6] || r<1e-12) return;
    x/=r; y/=r; z/=r;
    int top=int(image[5]);
    double yl[121],dx[121],dy[121],dz[121];
    double re=1,im=0,prev_re=0,prev_im=0;
    for(int m=0;m<=top;++m)
    {
        double a=0,b=1,da=0,db=0,ratio=1;
        for(int j=1;j<=2*m;++j) ratio/=j;
        double rx=-m*(2*m-1)*prev_re,ix=-m*(2*m-1)*prev_im;
        for(int l=m;l<=top;++l)
        {
            int lm=l*l+(m?2*m-1:0);
            double c=sqrt((2*l+1)*(m?2.:1.)*ratio/(4*M_PI));
            yl[lm]=c*b*re;
            dx[lm]=c*b*rx; dy[lm]=-c*b*ix; dz[lm]=c*db*re;
            if(m)
            {
                yl[lm+1]=c*b*im;
                dx[lm+1]=c*b*ix; dy[lm+1]=c*b*rx; dz[lm+1]=c*db*im;
            }
            double next=((2*l+1)*z*b-(l+m)*a)/(l+1-m);
            double dn=((2*l+1)*(b+z*db)-(l+m)*da)/(l+1-m);
            a=b; b=next; da=db; db=dn;
            ratio*=double(l+1-m)/(l+1+m);
        }
        prev_re=re; prev_im=im;
        re=-(2*m+1)*(x*prev_re-y*prev_im);
        im=-(2*m+1)*(y*prev_re+x*prev_im);
    }
    const double* tab=tables+int(image[3]);
    double radial=0,gx=0,gy=0,gz=0;
    for(int i=0;i<int(image[4]);++i,tab+=5)
    {
        if(r>=tab[0]) continue;
        double h=tab[1];
        int j=int(r/h),l=int(tab[2]);
        double t=r/h-j;
        const double* p=tables+int(tab[3])+2*j;
        double f=(1-t)*(1-t)*((1+2*t)*p[0]+h*t*p[1])+t*t*((3-2*t)*p[2]+h*(t-1)*p[3]);
        double df=6*t*(1-t)*(p[2]-p[0])/h+(1-t)*(1-3*t)*p[1]+t*(3*t-2)*p[3];
        int offset=int(tab[4]);
        if(mapping && offset>=0)
        {
            offset=int(mapping[offset]);
            if(offset<0) continue;
        }
        const int first=offset<0 ? -offset-1 : offset;
        for(int m=0;m<=2*l;++m)
        {
            int lm=l*l+m;
            const int index=k+(first+m)*s;
            if(sample)
            {
                const double dot=x*dx[lm]+y*dy[lm]+z*dz[lm];
                const double component=df*yl[lm]-f*dot/r;
                atomicAdd(result+index,x*component+f*dx[lm]/r);
                atomicAdd(result+index+width,y*component+f*dy[lm]/r);
                atomicAdd(result+index+2*width,z*component+f*dz[lm]/r);
                continue;
            }
            const double weight=offset<0 ? psi[index] : phi[index];
            radial+=df*weight*yl[lm];
            gx+=f*weight*dx[lm]; gy+=f*weight*dy[lm]; gz+=f*weight*dz[lm];
        }
    }
    if(sample) return;
    radial-=(x*gx+y*gy+z*gz)/r;
    const int column=3*(blockIdx.y*groups+k/width);
    atomicAdd(result+column,gx/r+x*radial);
    atomicAdd(result+column+1,gy/r+y*radial);
    atomicAdd(result+column+2,gz/r+z*radial);
}

__global__ void ionic_pairs(double* o,double* back,const double* q,int n,double* dw)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    double value=0;
    if(i<n)
    {
        const int j=i+n*blockIdx.y;
        const double v=o[j];
        const double b=back[j];
        const double w=q[4*blockIdx.y+3];
        value=2*v*v*b;
        o[j]=4*v*b*w;
        back[j]=2*v*v*w;
    }
    using Reduction=cub::BlockReduce<double,256>;
    __shared__ Reduction::TempStorage scratch;
    const double sum=Reduction(scratch).Sum(value);
    if(threadIdx.x==0) atomicAdd(dw+blockIdx.y,sum);
}

namespace rirs
{
// For a real-space column B and its derivative C, the site-resolved scalar
// product is diag(U C_modes^T B_modes U^T), where U is the inverse real DFT.
// Keep the full small matrix until reconstruction. A trace loses site forces.
inline void site_products(cublasHandle_t h,int cells,int rows,double* left,int ld_left,
                          double* right,int ld_right,double sign,double* sum)
{
    const double one=1;
    if(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,cells,cells,rows,&sign,left,ld_left,right,ld_right,&one,sum,cells))
        throw std::runtime_error("site force product");
}

inline void gradient_modes(cublasHandle_t h,int n,int s,int b,int cells,int real,int width,
                           const TranslationBasis& basis,const PackedBasis& y,int k,
                           double* weighted,double* derivative,double* packed,double* scratch,double* sum)
{
    const double one=1;
    const double zero=0;
    const int pairs=(cells-real)/2;
    const int entries=cells*cells;
    const int mode_offset=n*s*real;
    contract_modes(h,n,s,b,real,scratch,derivative,y.matrix,true);
    if(pairs)
    {
        pack_modes<<<dim3((s*b+255)/256,pairs),256>>>(derivative+s*b*real,packed,s,b);
        contract_modes(h,n,2*s,2*b,pairs,scratch+mode_offset,packed,y.matrix+n*b*real,true);
    }
    // Motion of each integration center, opposite sign to motion of a basis.
    site_products(h,cells,n*s,scratch,n*s,weighted,n*s,-1.,sum+k*entries);
    // Contract contiguous columns in large tiles. Split the result at family
    // boundaries only for the final site sums, preserving separate owners.
    for(int j=0;j<b;j+=width)
    {
        const int w=std::min(width,b-j);
        if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_N,n,w,s,&one,weighted,n,n*s,
                                     derivative+s*j,s,s*b,&zero,scratch,n,n*w,real))
            throw std::runtime_error("real force modes");
        if(pairs) for(int part=0;part<2;++part)
        {
            double* block=packed+2*s*(j+b*part);
            double* out=scratch+n*w*(real+part);
            if(cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_N,n,w,2*s,&one,
                                         weighted+mode_offset,n,2*n*s,block,2*s,4*s*b,
                                         &zero,out,n,2*n*w,pairs))
                throw std::runtime_error("paired force modes");
        }
        for(int f=0;f+1<int(basis.first.size());++f)
        {
            const int begin=std::max(j,basis.first[f]);
            const int end=std::min(j+w,basis.first[f+1]);
            if(begin<end)
                site_products(h,cells,n*(end-begin),scratch+n*(begin-j),n*w,
                              y.matrix+n*begin,n*b,1.,sum+f*entries);
        }
    }
}

// The image adjoint for shift r is sum_t weighted(t)^T y(t+r).
// Its DFT is conj(weighted_hat) * y_hat. Transform back before multiplying
// by the image separation, which need not be a minimum-image vector.
inline void strain_projection(cublasHandle_t h, int n, int s, int cells, int real, int b,
                              const double* y, PeriodicProjection& op)
{
    const int pairs = (cells-real)/2;
    const double one = 1.;
    const double zero = 0.;
    const double minus = -1.;
    const double* w = op.modes.ptr;
    double* c = op.transformed.ptr;
    if (cublasDgemmStridedBatched(h,CUBLAS_OP_T,CUBLAS_OP_N,s,b,n,&one,w,n,n*s,
                                  y,n,n*b,&zero,c,s,s*b,real))
        throw std::runtime_error("real strain modes");
    if (pairs)
    {
        w += real*n*s;
        y += real*n*b;
        c += real*s*b;
        for (int part=0; part<2; ++part)
        {
            const double* sign = part ? &minus : &one;
            double* out = c+part*s*b;
            if (cublasDgemmStridedBatched(h,CUBLAS_OP_T,CUBLAS_OP_N,s,b,n,&one,w,n,2*n*s,
                    y+part*n*b,n,2*n*b,&zero,out,s,2*s*b,pairs) ||
                cublasDgemmStridedBatched(h,CUBLAS_OP_T,CUBLAS_OP_N,s,b,n,sign,w+n*s,n,2*n*s,
                    y+(1-part)*n*b,n,2*n*b,&one,out,s,2*s*b,pairs))
                throw std::runtime_error("paired strain modes");
        }
    }
    transform(h,s*b,cells,op.transformed.ptr,op.inverse.ptr,op.psi.ptr,true);
}

inline void ionic_projection(cublasHandle_t h,int n,int s,int k,int limit,const TranslationGrid& grid,
                             const TranslationBasis& basis,const PackedBasis& y,double* tables,
                             PeriodicProjection& op,double* values,double* gradients,double* displaced,
                             double* moments, double* images)
{
    const int cells=grid.cells;
    const int all=cells*s;
    const int b=basis.channels;
    const int stride=cells*cells*grid.sublattices.size();
    const int block_size=b*cells*s;
    if(y.d)
    {
        // The off-lattice centers still have independent images. A block of
        // s points moves with one actual site, even for a partially filled tile.
        const double one=1;
        const double zero=0;
        if(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,all,y.d,n,&one,values,n,y.defects.ptr,n,&zero,op.psi.ptr,all))
            throw std::runtime_error("off-site ionic adjoint");
        op.images.upload(basis.defect_images);
        const int count=basis.image_atoms.size();
        if (count) ionic_sample<false><<<dim3((all+127)/128,count),128>>>(op.translated.ptr,all,op.images.ptr,
                                                               tables,nullptr,op.psi.ptr,displaced,nullptr,cells,s);
    }
    transform(h,n*s,cells,values,op.forward.ptr,op.modes.ptr,false);
    op.images.upload(basis.images[k]);
    const int count=basis.images[k].size()/7;
    if (!count) return;
    if (images)
    {
        strain_projection(h,n,s,cells,grid.self_conjugate,b,y.matrix,op);
        ionic_sample<false><<<dim3((s+127)/128,count),128>>>(op.points.ptr,s,op.images.ptr,
            tables,nullptr,op.psi.ptr,images,nullptr,1,s);
    }
    cudaMemset(gradients,0,3*block_size*sizeof(double));
    ionic_sample<true><<<dim3((s+127)/128,count),128>>>(op.points.ptr,s,op.images.ptr,tables,
                                                        nullptr,nullptr,gradients,nullptr,1,block_size);
    for(int axis=0;axis<3;++axis)
    {
        transform(h,b*s,cells,gradients+axis*block_size,op.forward.ptr,op.transformed.ptr,false);
        gradient_modes(h,n,s,b,cells,grid.self_conjugate,limit,basis,y,k,op.modes.ptr,
                       op.transformed.ptr,op.packed.ptr,values,moments+axis*stride);
    }
}

inline void image_virial(double* strain, const double* grad, const double* image, const double* center)
{
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            strain[3*i+j] += grad[i] * (image[j] - center[j]);
}

inline void periodic_strain(const std::vector<double>& images, const Sublattice& group,
                            const double* gradients, double* strain)
{
    if (images.empty()) return;
    std::vector<double> host(3*(images.size()/7));
    if (cudaMemcpy(host.data(),gradients,host.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("periodic image gradients");
    for (size_t i=0; i<images.size()/7; ++i)
        image_virial(strain,host.data()+3*i,images.data()+7*i,group.origin.data());
}

inline void displaced_forces(const TranslationBasis& basis,const Sublattice& group,
                             double* gradients,double* forces,double* strain)
{
    if(basis.image_atoms.empty()) return;
    const size_t cells=group.sites.size();
    std::vector<double> host(3*cells*basis.image_atoms.size());
    if(cudaMemcpy(host.data(),gradients,host.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("displaced forces");
    for(size_t image=0;image<basis.image_atoms.size();++image)
        for(size_t t=0;t<cells;++t)
        {
            const int atom=group.sites[t].atom;
            if(atom<0) continue;
            if (strain)
                image_virial(strain,host.data()+3*(image*cells+t),basis.defect_images.data()+7*image,
                             group.sites[t].center.data());
            for(int axis=0;axis<3;++axis)
            {
                const double value=host[3*(image*cells+t)+axis];
                forces[3*basis.image_atoms[image]+axis]+=value;
                forces[3*atom+axis]-=value;
            }
        }
}

inline void reconstruct_forces(const TranslationGrid& grid,double* moments,double* forces)
{
    const int cells=grid.cells;
    const int families=grid.sublattices.size();
    std::vector<double> host(3*families*cells*cells);
    if(cudaMemcpy(host.data(),moments,host.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("periodic force moments");
    for(int axis=0;axis<3;++axis)
        for(int k=0;k<families;++k)
        {
            const double* sums=host.data()+(axis*families+k)*cells*cells;
            for(int t=0;t<cells;++t)
            {
                const int atom=grid.sublattices[k].sites[t].atom;
                if(atom<0) continue;
                long double value=0;
                for(int j=0;j<cells;++j)
                    for(int i=0;i<cells;++i)
                        value+=sums[i+j*cells]*grid.inverse[t+i*cells]*grid.inverse[t+j*cells];
                forces[3*atom+axis]+=value;
            }
        }
}

extern "C" void periodic_response(cublasHandle_t h,int n,int m,int p,double* xd,double* tables,
                                  TranslationGrid& grid,double* forces,double* strain)
{
    const int cells=grid.cells;
    const int real=grid.self_conjugate;
    const int width=std::min(n,128);
    const int channels=std::max(m,p);
    const int defects=grid.aux.defects.size()+grid.ao.defects.size();
    const size_t images=grid.aux.image_atoms.size()+grid.ao.image_atoms.size();
    const int max_columns=std::max({channels,int(grid.aux.defects.size())*cells,int(grid.ao.defects.size())*cells});
    const ImageWorkspace workspace(grid, strain != nullptr);
    const size_t fixed=size_t(n)*defects+size_t(2)*width*channels+
                       grid.transform.size()+grid.inverse.size()+grid.ao.index.size()+grid.aux.index.size()+
                       defects+workspace.descriptors+workspace.gradients+
                       3*cells*images+3*grid.sublattices.size()*cells*cells;
    const size_t per_point=size_t(3)*n*cells+max_columns+6*channels+5*cells+4;
    const int cap=std::min(128,65535/cells);
    const int limit=sampling_tile_points(fixed,per_point,cap);
    std::printf("IONIC_TILE,%d,%d,%d,%d,%d\n", n, cells, defects, width, limit);
    std::printf("IONIC_IMAGES,%zu,%zu\n", workspace.descriptors, workspace.gradients);
    const size_t samples=std::max(size_t(n)*limit*cells,size_t(width)*channels);
    PeriodicProjection op;
    DeviceTile ao;
    DeviceTile aux;
    DeviceTile gradient;
    DeviceTile offsite;
    DeviceTile moments;
    DeviceTile weights;
    DeviceTile image_gradients;
    image_gradients.reserve(workspace.gradients);
    op.images.reserve(workspace.descriptors);
    ao.reserve(samples);
    aux.reserve(size_t(n)*limit*cells);
    gradient.reserve(size_t(3)*limit*channels);
    moments.clear(3*grid.sublattices.size()*cells*cells);
    op.forward.upload(grid.transform);
    op.inverse.upload(grid.inverse);
    op.modes.reserve(samples);
    op.psi.reserve(size_t(limit)*max_columns);
    op.transformed.reserve(size_t(limit)*channels);
    op.packed.reserve(size_t(2)*limit*channels);
    PackedBasis density;
    PackedBasis potential;
    double* v=xd+size_t(n)*m;
    density.begin(h,n,cells,width,grid.ao,xd,op.forward.ptr,ao.ptr,op.modes.ptr);
    potential.begin(h,n,cells,width,grid.aux,v,op.forward.ptr,ao.ptr,op.modes.ptr);
    for(int k=0;k<int(grid.sublattices.size());++k)
    {
        Sublattice& group=grid.sublattices[k];
        offsite.clear(3*cells*images);
        const size_t offset = 3*(grid.ao.images[k].size()/7);
        if (strain) image_gradients.clear(offset+3*(grid.aux.images[k].size()/7));
        double* auxiliary = image_gradients.ptr ? image_gradients.ptr + offset : nullptr;
        double* displaced=images ? offsite.ptr+3*cells*grid.ao.image_atoms.size() : nullptr;
        for(int first=0;first<int(group.kept.size());first+=limit)
        {
            const int s=std::min(limit,int(group.kept.size())-first);
            const int all=cells*s;
            site_points(grid,group,first,s,op.points,op.translated);
            op.contract(h,n,s,cells,real,grid.ao,k,tables,density,ao.ptr,true);
            op.contract(h,n,s,cells,real,grid.aux,k,tables,potential,aux.ptr,true);
            weights.clear(all);
            ionic_pairs<<<dim3((n+255)/256,all),256>>>(ao.ptr,aux.ptr,op.translated.ptr,n,weights.ptr);
            ionic_projection(h,n,s,k,limit,grid,grid.ao,density,tables,op,ao.ptr,gradient.ptr,offsite.ptr,
                             moments.ptr,image_gradients.ptr);
            ionic_projection(h,n,s,k,limit,grid,grid.aux,potential,tables,op,aux.ptr,gradient.ptr,displaced,
                             moments.ptr,auxiliary);
            std::vector<double> dw(all);
            if(cudaMemcpy(dw.data(),weights.ptr,all*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
                throw std::runtime_error("quadrature weight adjoint");
            for(int t=0;t<cells;++t) if(group.sites[t].atom>=0)
                for(int j=0;j<s;++j)
                    group.sites[t].weights[group.kept[first+j]]*=dw[t*s+j];
        }
        displaced_forces(grid.ao,group,offsite.ptr,forces,strain);
        displaced_forces(grid.aux,group,displaced,forces,strain);
        if (strain)
        {
            periodic_strain(grid.ao.images[k],group,image_gradients.ptr,strain);
            periodic_strain(grid.aux.images[k],group,auxiliary,strain);
        }
    }
    reconstruct_forces(grid,moments.ptr,forces);
}
}
#endif
