#ifndef RIRS_POTENTIAL_MODES_CUH
#define RIRS_POTENTIAL_MODES_CUH

#include <cub/block/block_reduce.cuh>

namespace rirs
{
// In a translated potential the displacement is -d for a basis column,
// +d for a displaced atom sampled from several grid origins. Pair opposite
// wave residues in the real cosine/sine order of translation_modes.
__global__ void mode_coefficients(int width,int b,int cols,int stride,const double* waves,const double* modes,
                                  const double* columns,double* coefficients)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i>=width) return;
    const size_t j=sample_column();
    if (j>=cols) return;
    const double* c=columns+6*(j%b);
    const double* mode=modes+2*(i+size_t(width)*(j/b));
    const double* q=waves+size_t(mode[0])*stride;
    const double phase=q[0]*c[0]+q[1]*c[1]+q[2]*c[2]+c[3];
    double sn;
    double cs;
    sincos(phase,&sn,&cs);
    const double v=mode[1]*q[3+int(c[4])];
    const bool sine=mode[1]<0. || mode[1]==2.;
    const double sign=mode[1]<0. ? -1. : 1.;
    const double scale=sine ? sign*q[3+int(c[4])] : v;
    double* out=coefficients+2*(i+size_t(width)*j);
    out[0]=scale*(sine ? -sn : cs);
    out[1]=scale*(sine ? cs : sn);
}

__global__ void mode_phases(int s,int count,int stride,const double* waves,const double* modes,
                            const double* points,int axis,double* phases)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    const size_t k=sample_column();
    if (i>=s || k>=count) return;
    const double* q=waves+size_t(modes[2*k])*stride;
    const double* r=points+size_t(i)*4;
    const double angle=q[0]*r[0]+q[1]*r[1]+q[2]*r[2];
    double sn;
    double cs;
    sincos(angle,&sn,&cs);
    double* out=phases+i+size_t(2)*s*k;
    out[0]=axis<0 ? cs : -sn*q[axis];
    out[s]=axis<0 ? sn : cs*q[axis];
}

template<bool gather>
__global__ void offsite_columns(int s,int cells,int b,double* physical,double* modes)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    const size_t j=sample_column();
    if (i>=s || j>=size_t(b)*cells) return;
    const int t=j%cells;
    const size_t col=j/cells;
    const size_t physical_id=i+size_t(s)*j;
    const size_t mode_id=i+size_t(s)*(col+t*size_t(b));
    if (gather) modes[mode_id]=physical[physical_id];
    else physical[physical_id]+=modes[mode_id];
}

__global__ void fold_gradient(int s,int b,int cells,const double* grad,const double* bar,
                              const double* points,double3 center,const double* atoms,
                              const double* owners,int axis,double* forces,double* strain)
{
    const size_t j=sample_column();
    const size_t col=j%b;
    const int t=j/b;
    if (t>=cells) return;
    const int owner=int(owners[t]);
    if (owner<0) return;
    double value=0.;
    double virial[3]={};
    for (int i=threadIdx.x;i<s;i+=blockDim.x)
    {
        const double a=grad[i+size_t(s)*j]*bar[i+size_t(s)*(t+cells*col)];
        value+=a;
        if (strain)
        {
            const double* r=points+4*i;
            virial[0]+=a*(r[0]-center.x);
            virial[1]+=a*(r[1]-center.y);
            virial[2]+=a*(r[2]-center.z);
        }
    }
    using Reduce=cub::BlockReduce<double,128>;
    __shared__ Reduce::TempStorage scratch;
    const double sum=Reduce(scratch).Sum(value);
    if (!threadIdx.x)
    {
        const int atom=int(atoms[6*col+5]);
        atomicAdd(forces+size_t(3)*atom+axis,sum);
        atomicAdd(forces+size_t(3)*owner+axis,-sum);
    }
    if (strain)
        for (int d=0;d<3;++d)
        {
            __syncthreads();
            const double component=Reduce(scratch).Sum(virial[d]);
            if (!threadIdx.x) atomicAdd(strain+3*axis+d,component);
        }
}

__global__ void mode_offset(int s,int cols,const double* grad,const double* bar,
                            const double* points,double3 center,int axis,double* strain)
{
    const size_t j=sample_column();
    if (j>=cols) return;
    double virial[3]={};
    for (int i=threadIdx.x;i<s;i+=blockDim.x)
    {
        const double a=grad[i+size_t(s)*j]*bar[i+size_t(s)*j];
        const double* r=points+4*i;
        virial[0]+=a*(r[0]-center.x);
        virial[1]+=a*(r[1]-center.y);
        virial[2]+=a*(r[2]-center.z);
    }
    using Reduce=cub::BlockReduce<double,128>;
    __shared__ Reduce::TempStorage scratch;
    for (int d=0;d<3;++d)
    {
        const double component=Reduce(scratch).Sum(virial[d]);
        if (!threadIdx.x) atomicAdd(strain+3*axis+d,component);
        __syncthreads();
    }
}

// Sum the Fourier-coefficient adjoint over every tile before differentiating.
// All centre phases are invariant at fixed fractional coordinates.
__global__ void mode_stress(int width,int b,int cols,int stride,int channels,const double* waves,const double* modes,
                            const double* columns,const double* correction,const double* adjoint,double* strain)
{
    const size_t j=sample_column();
    if (j>=cols) return;
    const double* c=columns+6*(j%b);
    const int h=int(c[4]);
    double virial[9]={};
    for (int i=threadIdx.x;i<width;i+=blockDim.x)
    {
        const double* mode=modes+2*(i+size_t(width)*(j/b));
        if (!mode[1]) continue;
        const double* q=waves+size_t(mode[0])*stride;
        const double angle=q[0]*c[0]+q[1]*c[1]+q[2]*c[2]+c[3];
        double sn;
        double cs;
        sincos(angle,&sn,&cs);
        const double* a=adjoint+2*(i+size_t(width)*j);
        const double weight=mode[1]==1. ? a[0]*cs+a[1]*sn : copysign(1.,mode[1])*(a[1]*cs-a[0]*sn);
        for (int k=0;k<3;++k)
        {
            virial[4*k]+=weight*q[3+h];
            for (int d=0;d<3;++d)
            {
                virial[3*k+d]+=weight*q[k]*q[3+h+(1+d)*channels];
                if (!mode[0]) virial[3*k+d]-=weight*correction[(3*k+d)*channels+h];
            }
        }
    }
    using Reduce=cub::BlockReduce<double,128>;
    __shared__ Reduce::TempStorage scratch;
    for (int i=0;i<9;++i)
    {
        const double component=Reduce(scratch).Sum(virial[i]);
        if (!threadIdx.x) atomicAdd(strain+i,component);
        __syncthreads();
    }
}

// Use half-sphere waves grouped by their residues modulo the primitive
// translation grid. Each residue multiplies only one primitive-cell panel.
struct FoldedPotential
{
    DeviceTile waves;
    DeviceTile correction;
    DeviceTile phase;
    DeviceTile amplitudes;
    DeviceTile owners;
    DeviceTile stress;
    DeviceTile force;
    const PotentialData* field=nullptr;
    int cells=0;
    int width=0;
    int nat=0;
    bool strain=false;

    struct Panel
    {
        DeviceTile columns;
        DeviceTile modes;
        DeviceTile coefficients;
        DeviceTile adjoint;
        int b=0;
        int cols=0;
    };
    Panel ideal;
    Panel offsite;

    void prepare_panel(Panel& p,const std::vector<double>& columns,const std::vector<double>& modes)
    {
        if (columns.empty()) return;
        p.b=dimension(columns.size()/6);
        const size_t total=size_t(p.b)*cells;
        p.cols=dimension(total);
        p.columns.upload(columns);
        p.modes.upload(modes);
        const size_t size=checked_product(2*size_t(width),total);
        p.coefficients.reserve(size);
        if (strain) p.adjoint.clear(size);
        const dim3 shape=sampling_grid((size_t(width)+127)/128,p.cols);
        mode_coefficients<<<shape,128>>>(width,p.b,p.cols,field->stride,waves.ptr,p.modes.ptr,
                                         p.columns.ptr,p.coefficients.ptr);
        sampling_check("RI-RS mode coefficients");
    }

    void init(const TranslationGrid& grid,bool differentiate,bool translate_defects)
    {
        field=grid.potential;
        if (!field) return;
        strain=differentiate;
        cells=grid.cells;
        nat=dimension(grid.family.size());
        waves.upload(field->waves);
        force.clear(size_t(3)*nat);
        if (strain)
        {
            correction.upload(field->correction);
            stress.clear(9);
        }
        std::vector<std::vector<size_t>> groups(cells);
        const int nx=grid.nx;
        const int ny=grid.ny;
        const int nz=grid.nz;
        for (size_t k=0;k<field->residues.size()/3;++k)
        {
            const int* q=field->residues.data()+3*k;
            const int x=(q[0]%nx+nx)%nx;
            const int y=(q[1]%ny+ny)%ny;
            const int z=(q[2]%nz+nz)%nz;
            const int id=x+nx*(y+ny*z);
            const int opposite=(nx-x)%nx+nx*((ny-y)%ny+ny*((nz-z)%nz));
            const int group=std::min(id,opposite);
            groups[group].push_back(2*k+size_t(id!=group));
            const int size=dimension(groups[group].size());
            width=std::max(width,size);
        }
        const size_t entries=size_t(cells)*width;
        dimension(2*entries);
        std::vector<double> modes(2*entries);
        for (int j=0;j<cells;++j)
        {
            const std::vector<size_t>& waves_in_mode=groups[grid.residues[j]];
            const bool sine=j>=grid.self_conjugate && (j-grid.self_conjugate)%2;
            for (size_t i=0;i<waves_in_mode.size();++i)
            {
                const size_t pos=2*(i+size_t(width)*j);
                modes[pos]=waves_in_mode[i]/2;
                modes[pos+1]=sine ? (waves_in_mode[i]%2 ? -2. : 2.) : 1.;
            }
        }
        std::vector<double> columns;
        const TranslationBasis& basis=grid.aux;
        for (size_t f=0;f<grid.sublattices.size();++f)
        {
            const Sublattice& group=grid.sublattices[f];
            int t=0;
            while (group.sites[t].atom<0) ++t;
            for (int j=basis.first[f];j<basis.first[f+1];++j)
            {
                const size_t id=basis.index[j+size_t(t)*basis.channels];
                const double* c=field->columns.data()+6*id;
                columns.insert(columns.end(),group.origin.begin(),group.origin.end());
                columns.insert(columns.end(),c+3,c+6);
            }
        }
        prepare_panel(ideal,columns,modes);
        if (!translate_defects || basis.defects.empty()) return;
        columns.clear();
        for (double id:basis.defects)
        {
            const double* c=field->columns.data()+6*size_t(id);
            columns.insert(columns.end(),c,c+6);
        }
        for (size_t i=1;i<modes.size();i+=2)
            if (std::abs(modes[i])==2.) modes[i]=-modes[i];
        prepare_panel(offsite,columns,modes);
    }

    // Query free memory after init: coefficients, adjoints and waves are resident.
    // Both panels reuse the same phase and amplitude buffers.
    size_t scratch() const
    {
        return size_t(2)*cells*width+std::max(ideal.cols,offsite.cols);
    }

    void reserve(int limit)
    {
        phase.reserve(checked_product(size_t(2)*cells*width,limit));
        amplitudes.reserve(size_t(limit)*std::max(ideal.cols,offsite.cols));
    }

    void project(cublasHandle_t h,const Panel& p,int s,double* points,int axis,
                 double* transform_matrix,double* out,double beta)
    {
        const int count=cells*width;
        const int w=2*width;
        phase.reserve(size_t(2)*s*count);
        amplitudes.reserve(size_t(s)*p.cols);
        const dim3 shape=sampling_grid((s+127)/128,count);
        mode_phases<<<shape,128>>>(s,count,field->stride,waves.ptr,p.modes.ptr,points,axis,phase.ptr);
        sampling_check("RI-RS folded phases");
        const double one=1.;
        const double zero=0.;
        if (cublasDgemmStridedBatched(h,CUBLAS_OP_N,CUBLAS_OP_N,s,p.b,w,&one,phase.ptr,s,size_t(s)*w,
                p.coefficients.ptr,w,size_t(p.b)*w,&zero,amplitudes.ptr,s,size_t(s)*p.b,cells))
            throw std::runtime_error("RI-RS wave modes");
        if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,s*p.b,cells,cells,&one,amplitudes.ptr,s*p.b,
                       transform_matrix,cells,&beta,out,s*p.b))
            throw std::runtime_error("RI-RS wave synthesis");
    }

    // Transpose synthesis, then contract quadrature before forming d/dq.
    void accumulate(cublasHandle_t h,Panel& p,int s,double* points,double* forward,double* bar)
    {
        if (!strain) return;
        const int count=cells*width;
        const int w=2*width;
        const dim3 shape=sampling_grid((s+127)/128,count);
        mode_phases<<<shape,128>>>(s,count,field->stride,waves.ptr,p.modes.ptr,points,-1,phase.ptr);
        sampling_check("RI-RS folded response phases");
        transform(h,s*p.b,cells,bar,forward,amplitudes.ptr,false);
        const double one=1.;
        if (cublasDgemmStridedBatched(h,CUBLAS_OP_T,CUBLAS_OP_N,w,p.b,s,&one,phase.ptr,s,size_t(s)*w,
                    amplitudes.ptr,s,size_t(s)*p.b,&one,p.adjoint.ptr,w,size_t(w)*p.b,cells))
            throw std::runtime_error("RI-RS wave response");
    }

    void finish(double* forces,double* virial,bool copy_forces)
    {
        if (!field) return;
        if (copy_forces)
        {
            std::vector<double> host(size_t(3)*nat);
            if (cudaMemcpy(host.data(),force.ptr,host.size()*sizeof(double),cudaMemcpyDeviceToHost))
                throw std::runtime_error("RI-RS offsite forces");
            for (size_t i=0;i<host.size();++i) forces[i]+=host[i];
        }
        if (!strain) return;
        for (Panel* p:{&ideal,&offsite})
        {
            if (!p->b) continue;
            mode_stress<<<sampling_grid(1,p->cols),128>>>(width,p->b,p->cols,field->stride,field->channels,
                  waves.ptr,p->modes.ptr,p->columns.ptr,correction.ptr,p->adjoint.ptr,stress.ptr);
            sampling_check("RI-RS folded stress");
        }
        double host[9];
        if (cudaMemcpy(host,stress.ptr,sizeof(host),cudaMemcpyDeviceToHost))
            throw std::runtime_error("RI-RS folded stress");
        for (int i=0;i<9;++i) virial[i]+=host[i];
    }
};
}
#endif
