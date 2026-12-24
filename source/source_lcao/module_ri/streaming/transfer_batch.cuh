#ifndef ABACUS_RIRS_TRANSFER_BATCH_CUH
#define ABACUS_RIRS_TRANSFER_BATCH_CUH

#include "transfer_batch.h"
#include <chrono>

namespace rirs
{
// Per shift: cos(q.J), sin(q.J), twist, followed by the J-l lookup.
// Per translation l the final table stores cos(q.l), sin(q.l).
template<bool scatter>
__global__ void gather_translation(TransferBatch grid, int n, int active, int l, int part,
                                    const double* mapping, double* packed)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = sample_column();
    if (i >= n || j >= active) return;
    const int col = mapping ? int(mapping[j]) : j;
    const int shift = col / grid.ao;
    const double* table = grid.translations + size_t(shift) * (grid.cells + 4);
    const int r = int(table[4+l]);
    const size_t source = i + size_t(n) * (col % grid.ao + size_t(r) * grid.ao);
    const size_t index = i + size_t(n) * j;
    if (grid.components == 1)
    {
        if (scatter) grid.response[source] += packed[index];
        else packed[index] = grid.density[source];
        return;
    }
    const double re = part ? -table[3] : table[2];
    const double im = part ? table[2] : table[3];
    if (!scatter)
        packed[index] = grid.density[2*source] * re + grid.density[2*source+1] * im;
    else
    {
        // Shifted meshes can have multiple twists in the same BvK class.
        atomicAdd(grid.response + 2*source, re * packed[index]);
        atomicAdd(grid.response + 2*source+1, im * packed[index]);
    }
}

template<bool scatter>
__global__ void fold_transfer(TransferBatch grid, size_t width, double* images, double* projected, bool add)
{
    const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= width) return;
    double re = 0.;
    double im = 0.;
    if (scatter)
    {
        re = projected[i];
        if (grid.parts == 2) im = projected[i + width];
    }
    for (int j = 0; j < grid.shifts; ++j)
    {
        const double* phase = grid.translations + size_t(j) * (grid.cells + 4);
        double& value = images[i + size_t(j) * width];
        if (scatter)
        {
            const double component = re * phase[0] + im * phase[1];
            value = add ? value + component : component;
        }
        else
        {
            re += value * phase[0];
            im += value * phase[1];
        }
    }
    if (!scatter)
    {
        projected[i] = re;
        if (grid.parts == 2) projected[i + width] = im;
    }
}

__global__ void pair_transfer(TransferBatch grid, int n, int s, int l, const double* points,
                              const double* o, double* pair, const double* projection, double* back, bool add)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= n) return;
    const size_t i = row + size_t(n) * blockIdx.y;
    const size_t width = size_t(n) * s;
    const double* phase = grid.translations + size_t(grid.shifts) * (grid.cells + 4) + 2*l;
    if (pair)
    {
        const double square = o[i] * o[i] * points[4*blockIdx.y+3];
        pair[i] += phase[0] * square;
        if (grid.parts == 2) pair[i + width] -= phase[1] * square;
    }
    if (projection)
    {
        double v = phase[0] * projection[i];
        if (grid.parts == 2) v -= phase[1] * projection[i+width];
        const double weighted = grid.weight * v;
        back[i] = add ? back[i] + weighted : weighted;
    }
}

// Four real GEMMs over the real quadrature samples. Reverse differentiates
// B = pair * psi with respect to pair and psi using conjugate transposes.
inline void project_pairs(cublasHandle_t h, int n, int s, int p, int parts, double* pair, double* psi,
                          double* integral, bool reverse, bool ionic, double weight)
{
    const double one = 1.;
    const double zero = 0.;
    const double minus = -1.;
    const double twice = 2. * weight;
    const double negative = -twice;
    for (int a = 0; a < parts; ++a)
        for (int b = 0; b < parts; ++b)
        {
            double* x = pair + size_t(a)*n*s;
            double* y = psi + size_t(b)*s*p;
            double* v = integral + size_t(a^b)*n*p;
            const bool subtract = a && b;
            const double* sign = subtract ? &minus : &one;
            const double* scale = subtract ? &negative : &twice;
            const double* beta = (ionic ? a : b) ? &one : &zero;
            cublasStatus_t status;
            if (!reverse) status = cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,p,s,sign,x,n,y,s,&one,v,n);
            else if (ionic) status = cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,s,p,n,scale,x,n,v,n,beta,y,s);
            else status = cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,s,p,sign,v,n,y,s,beta,x,n);
            if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("RI-RS transfer projection");
        }
}

// The complementary field and its adjoint use the reduced q panel.
// Short-range samples still carry image separations for the virial.
inline void transfer_potential(const TransferPotential& split, cublasHandle_t h, int s, int cols,
                               const double* points, double* y, std::vector<double>* forces)
{
    if (!split.workspace) split.workspace=std::make_shared<SitePotential>();
    const double3 center=make_double3(split.center[0],split.center[1],split.center[2]);
    split.workspace->direct.project(h,split.field,s,points,cols,y,split.owner,center,forces,split.atoms);
}

// Device synchronization is confined to opt-in profiling runs.
inline double transfer_time()
{
    if (cudaDeviceSynchronize()) throw std::runtime_error("RI-RS profiling synchronization");
    const std::chrono::steady_clock::duration now=std::chrono::steady_clock::now().time_since_epoch();
    return std::chrono::duration<double>(now).count();
}

inline void measure(double& total,double& previous)
{
    const double end=transfer_time();
    total+=end-previous;
    previous=end;
}

extern "C" void transfer_batch_v3(const TransferBatch* grids,int nq,cublasHandle_t h,int n,int s,int count,int m,
                                  double* points,double* images,double* tables,double* phi,double* psi,
                                  double* bars,double* mapping,int active,double* packed,bool reverse,bool ionic,
                                  const TransferPotential* split,TransferProfile* profile)
{
    if (!n || !s) return;
    const TransferBatch& grid=grids[0];
    double stamp=profile ? transfer_time() : 0.;
    const int p = grid.aux;
    const int columns = grid.shifts * p;
    if (count > 0 && profile)
    {
        const dim3 atoms=sampling_grid((size_t(s)+127)/128,count);
        sampling_clear(phi,size_t(s)*m);
        sample_grid<<<atoms,128>>>(points,s,images,tables,phi,nullptr,mapping,count,nullptr,0);
        measure(profile->phi,stamp);
        sampling_clear(psi,size_t(s)*columns);
        sample_grid<<<atoms,128>>>(points,s,images,tables,nullptr,psi,mapping,count,nullptr,0);
        measure(profile->psi,stamp);
    }
    else if (count > 0) sample_batch(s,m,columns,count,points,images,tables,phi,psi,mapping);
    else count = -count;
    const size_t ns = size_t(n)*s;
    const size_t sp = size_t(s)*p;
    double* o = grid.scratch + sp*grid.parts;
    double* back = o + ns*(1+2*grid.parts);
    double* dphi = back + ns;
    const size_t blocks = (sp+255)/256;
    for (int k=0;k<nq;++k)
    {
        const TransferBatch& q=grids[k];
        double* y=q.scratch;
        double* pair=y+sp*q.parts+ns;
        double* projection=pair+ns*q.parts;
        if (psi) fold_transfer<false><<<blocks,256>>>(q,sp,psi,y,false);
        const int field_columns=dimension(size_t(p)*q.parts);
        if (split && split[k].field.stride) transfer_potential(split[k],h,s,field_columns,points,y,nullptr);
        if (profile) measure(profile->fourier,stamp);
        if (reverse) project_pairs(h,n,s,p,q.parts,projection,y,q.integral,true,false,q.weight);
        if (!reverse || ionic) sampling_clear(pair,ns*q.parts);
        if (profile) measure(profile->projection,stamp);
    }
    if (ionic)
    {
        sampling_clear(bars,s+size_t(3)*count);
        sampling_clear(dphi,size_t(s)*active);
    }
    const dim3 cols = sampling_grid((size_t(n)+255)/256,active);
    const dim3 rows((size_t(n)+255)/256,s);
    const double* indices = mapping ? mapping+m : nullptr;
    const double one = 1.;
    const double zero = 0.;
    // ionic_pairs scales d(phi) by four. Recover the XD multiplier
    // before the shared sample derivative applies that factor itself.
    const double density_factor = ionic ? .25 : 1.;
    // The sampled density for a translation carries only the mesh twist.
    // Distribute its square to each q, then contract the sum of adjoints.
    for (int l = 0; l < grid.cells; ++l)
        for (int part = 0; part < grid.components; ++part)
        {
            gather_translation<false><<<cols,256>>>(grid,n,active,l,part,indices,packed);
            if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,s,active,&one,packed,n,phi,s,&zero,o,n))
                throw std::runtime_error("RI-RS transfer AO sampling");
            for (int k=0;k<nq;++k)
            {
                const TransferBatch& q=grids[k];
                double* pair=q.scratch+sp*q.parts+ns;
                double* squares=!reverse || ionic ? pair : nullptr;
                double* projection=reverse ? pair+ns*q.parts : nullptr;
                const bool add=k>0;
                pair_transfer<<<rows,256>>>(q,n,s,l,points,o,squares,projection,back,add);
            }
            if (!reverse) continue;
            if (ionic)
            {
                ionic_pairs<<<rows,256>>>(o,back,points,n,bars);
                if (cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,s,active,n,&one,o,n,packed,n,&one,dphi,s))
                    throw std::runtime_error("RI-RS transfer AO derivative");
            }
            else response<<<rows,256>>>(o,back,points,n);
            if (grid.response)
            {
                if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,active,s,&density_factor,o,n,phi,s,&zero,packed,n))
                    throw std::runtime_error("RI-RS transfer AO response");
                gather_translation<true><<<cols,256>>>(grid,n,active,l,part,indices,packed);
            }
        }
    if (profile) measure(profile->contraction,stamp);
    for (int k=0;k<nq;++k)
    {
        const TransferBatch& q=grids[k];
        double* y=q.scratch;
        double* pair=y+sp*q.parts+ns;
        if (!reverse || ionic) project_pairs(h,n,s,p,q.parts,pair,y,q.integral,reverse,ionic,q.weight);
        if (profile) measure(profile->projection,stamp);
        if (ionic)
        {
            const int field_columns=dimension(size_t(p)*q.parts);
            if (split && split[k].field.stride) transfer_potential(split[k],h,s,field_columns,points,y,split[k].forces);
            const bool add=k>0;
            fold_transfer<true><<<blocks,256>>>(q,sp,psi,y,add);
            if (profile) measure(profile->fourier,stamp);
        }
    }
    if (ionic && count)
    {
        const dim3 atoms = sampling_grid((size_t(s)+127)/128,count);
        double* image_gradients = bars + s;
        ionic_sample<false,false><<<atoms,128>>>(points,s,images,tables,dphi,psi,image_gradients,mapping,1,s,count);
        if (profile) measure(profile->derivative,stamp);
    }
    sampling_check("RI-RS transfer quadrature");
}

extern "C" void transfer_batch_v2(const TransferBatch& grid,cublasHandle_t h,int n,int s,int count,int m,
                                  double* points,double* images,double* tables,double* phi,double* psi,
                                  double* bars,double* mapping,int active,double* packed,bool reverse,bool ionic,
                                  const TransferPotential* split)
{
    transfer_batch_v3(&grid,1,h,n,s,count,m,points,images,tables,phi,psi,bars,mapping,active,packed,
                      reverse,ionic,split,nullptr);
}
}
#endif
