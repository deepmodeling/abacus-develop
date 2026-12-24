#ifndef ABACUS_RIRS_TRANSFER_BATCH_CUH
#define ABACUS_RIRS_TRANSFER_BATCH_CUH

#include "transfer_batch.h"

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
__global__ void fold_transfer(TransferBatch grid, size_t width, double* images, double* projected)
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
        if (scatter) value = re * phase[0] + im * phase[1];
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
                              double* o, double* pair, const double* projection, double* back)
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
        if (back) back[i] = grid.weight * v;
        else o[i] *= grid.weight * v * points[4*blockIdx.y+3];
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

extern "C" void transfer_batch_v2(const TransferBatch& grid,cublasHandle_t h,int n,int s,int count,int m,
                                  double* points,double* images,double* tables,double* phi,double* psi,
                                  double* bars,double* mapping,int active,double* packed,bool reverse,bool ionic,
                                  const TransferPotential* split)
{
    if (!n || !s) return;
    const int p = grid.aux;
    const int columns = grid.shifts * p;
    if (count > 0) sample_batch(s,m,columns,count,points,images,tables,phi,psi,mapping);
    else count = -count;
    const size_t ns = size_t(n)*s;
    const size_t sp = size_t(s)*p;
    double* y = grid.scratch;
    double* o = y + sp*grid.parts;
    double* pair = o + ns;
    double* projection = pair + ns*grid.parts;
    double* back = projection + ns*grid.parts;
    double* dphi = back + ns;
    const size_t blocks = (sp+255)/256;
    if (psi) fold_transfer<false><<<blocks,256>>>(grid,sp,psi,y);
    const int field_columns=dimension(size_t(p)*grid.parts);
    if (split) transfer_potential(*split,h,s,field_columns,points,y,nullptr);
    if (reverse) project_pairs(h,n,s,p,grid.parts,projection,y,grid.integral,true,false,grid.weight);
    if (!reverse || ionic) sampling_clear(pair,ns*grid.parts);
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
    double* squares = !reverse || ionic ? pair : nullptr;
    double* response = reverse ? projection : nullptr;
    double* local = ionic ? back : nullptr;
    for (int l = 0; l < grid.cells; ++l)
        for (int part = 0; part < grid.components; ++part)
        {
            gather_translation<false><<<cols,256>>>(grid,n,active,l,part,indices,packed);
            if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_T,n,s,active,&one,packed,n,phi,s,&zero,o,n))
                throw std::runtime_error("RI-RS transfer AO sampling");
            pair_transfer<<<rows,256>>>(grid,n,s,l,points,o,squares,response,local);
            if (!reverse) continue;
            if (ionic)
            {
                ionic_pairs<<<rows,256>>>(o,back,points,n,bars);
                if (cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,s,active,n,&one,o,n,packed,n,&one,dphi,s))
                    throw std::runtime_error("RI-RS transfer AO derivative");
            }
            if (grid.response)
            {
                if (cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,n,active,s,&density_factor,o,n,phi,s,&zero,packed,n))
                    throw std::runtime_error("RI-RS transfer AO response");
                gather_translation<true><<<cols,256>>>(grid,n,active,l,part,indices,packed);
            }
        }
    if (!reverse) project_pairs(h,n,s,p,grid.parts,pair,y,grid.integral,false,false,grid.weight);
    if (ionic)
    {
        project_pairs(h,n,s,p,grid.parts,pair,y,grid.integral,true,true,grid.weight);
        if (split) transfer_potential(*split,h,s,field_columns,points,y,split->forces);
        fold_transfer<true><<<blocks,256>>>(grid,sp,psi,y);
        if (count)
        {
            const dim3 atoms = sampling_grid((size_t(s)+127)/128,count);
            ionic_sample<false><<<atoms,128>>>(points,s,images,tables,dphi,psi,bars+s,mapping,1,s,count);
        }
    }
    sampling_check("RI-RS transfer quadrature");
}
}
#endif
