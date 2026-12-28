#ifndef ABACUS_RIRS_BLOCH_SAMPLES_H
#define ABACUS_RIRS_BLOCH_SAMPLES_H
#include "kernels.h"
#include "distributed_matrix.h"
#include "distribution.h"
#include "gpu.h"
#include "bloch.h"
#include "sampling.h"
#include <algorithm>

namespace rirs
{
inline void zero_buffer(Buffer& b, size_t words)
{
    if (!words) return;
    b.reserve(words);
    const size_t bytes=words*sizeof(double);
    distributed::check(cudaMemset(b.data,0,bytes),"clear Bloch matrix");
}

struct OrbitalImage
{
    std::vector<int> offsets={0};
    std::vector<int> index;
    Row values;

    void append(const Complex* row,int m,int parts)
    {
        for (int i=0; i<m; ++i)
        {
            if (row[i]==Complex()) continue;
            index.push_back(i);
            values.push_back(row[i].real());
            if (parts==2) values.push_back(row[i].imag());
        }
        const int end=dimension(index.size());
        offsets.push_back(end);
    }
};

struct DeviceImage
{
    DeviceBuffer<int> indices;
    DeviceBuffer<int> positions;
    Buffer values;
    Buffer conjugated;
    SparseOrbitals direct;
    SparseOrbitals adjoint;

    void load(OrbitalImage& host, int m, int parts)
    {
        const int rows=dimension(host.offsets.size()-1);
        const int nnz=dimension(host.index.size());
        indices.load(host.index);
        positions.load(host.offsets);
        values.load(host.values);
        direct={rows,m,nnz,positions.data,indices.data,values.data,parts==2};
        adjoint=direct;
        if (parts==2)
        {
            for (size_t i=1; i<host.values.size(); i+=2) host.values[i]*=-1.;
            conjugated.load(host.values);
            adjoint.values=conjugated.data;
        }
    }
};

// One owner per working q group retains D(R) for the derivative pass.
struct SpinDensity
{
    std::vector<Row> blocks;
    size_t words=0;
    void upload(int r,int rank,int size,MPI_Comm comm,Buffer& device) const
    {
        const int owner=r%size;
        Row temporary;
        if (rank!=owner) temporary.resize(words);
        double* data=rank==owner ? const_cast<double*>(blocks[r].data()) : temporary.data();
        if (size>1) matrix_chunks(words,1,[&](size_t first,int length) {
            Parallel_Common::bcast_data(data+first,length,comm,owner);
        });
        device.reserve(words);
        distributed::upload(device.data,data,words);
    }
};

struct BlochSamples
{
    const Mesh& mesh;
    const Geometry& g;
    int parts;
    int n;
    int m;
    int rows;
    size_t stride;
    std::vector<int> owned;
    std::vector<int> local;
    std::vector<DeviceImage> all;
    std::vector<DeviceImage> slab;
    Buffer ids;
    BlasHandle library;
    SparseWorkspace workspace;
    Buffer density;
    Buffer adjoint;
    /// Possible nonzero XD cells. An empty mask disables screening.
    std::vector<int> support;

    BlochSamples(const Mesh& k,const Geometry& geometry,int components)
        : mesh(k),g(geometry),parts(components)
    {
    }

    template<class Basis>
    void sample(const distributed::ProcessGrid& grid,const Points& points,const Basis& basis,double cutoff)
    {
        n=dimension(points.size());
        m=g.ao.back();
        owned=grid.sampling_rows(n);
        rows=dimension(owned.size());
        stride=size_t(rows)*m*parts;
        local.assign(n,-1);
        for (int i=0; i<rows; ++i) local[owned[i]]=i;
        const Row indices(owned.begin(),owned.end());
        ids.load(indices);
        std::vector<OrbitalImage> full(mesh.count);
        std::vector<OrbitalImage> sample_rows(mesh.count);
        Matrix entries(size_t(m)*mesh.count);
        std::vector<Complex> phase;
        std::vector<int> cell;
        for (const Image& image:g.images)
        {
            const Complex twist=Mesh::phase(mesh.origin,image.second);
            const int r=mesh.index(image.second);
            phase.push_back(twist);
            cell.push_back(r);
        }
        for (int i=0; i<n; ++i)
        {
            std::fill(entries.begin(),entries.end(),Complex());
            for (size_t j=0; j<g.images.size(); ++j)
            {
                const Point delta=points[i]-g.centers[j];
                if (delta.norm()>=cutoff) continue;
                const int atom=g.images[j].first;
                const int width=g.width(atom);
                Row phi(width);
                evaluate(basis[g.type[atom]],delta,phi.data(),1);
                Complex* first=entries.data()+size_t(cell[j])*m+g.ao[atom];
                for (int l=0; l<width; ++l) first[l]+=phase[j]*phi[l];
            }
            for (int r=0; r<mesh.count; ++r)
            {
                const Complex* row=entries.data()+size_t(r)*m;
                full[r].append(row,m,parts);
                if (local[i]>=0) sample_rows[r].append(row,m,parts);
            }
        }
        std::vector<DeviceImage> entire(mesh.count);
        std::vector<DeviceImage> subset(mesh.count);
        size_t entries_count=0;
        for (int r=0; r<mesh.count; ++r)
        {
            entire[r].load(full[r],m,parts);
            subset[r].load(sample_rows[r],m,parts);
            entries_count+=full[r].index.size();
        }
        all.swap(entire);
        slab.swap(subset);
    }

    int add(int r,int t) const
    {
        const int minus=mesh.opposite(t);
        return mesh.difference(mesh.cells[r],mesh.cells[minus]);
    }

    void contract_density(const SpinDensity& d,int rank,int size,MPI_Comm comm)
    {
        // Only a single-rank real slab owns every D(R). Never infer a
        // structural zero from a missing remote block or a small norm.
        support.clear();
        if (size == 1 && rows && parts == 1) support.assign(mesh.count, 0);
        const size_t words=checked_product(stride,mesh.count);
        zero_buffer(density,words);
        zero_buffer(adjoint,words);
        Buffer dm;
        for (int r=0; r<mesh.count; ++r)
        {
            if (!support.empty())
            {
                const Row& block = d.blocks[r];
                if (std::all_of(block.begin(), block.end(), [](double value) { return value == 0.; })) continue;
            }
            d.upload(r,rank,size,comm,dm);
            if (!rows) continue;
            for (int t=0; t<mesh.count; ++t)
            {
                const int out=add(r,t);
                if (!support.empty() && slab[t].direct.entries) support[out] = 1;
                double* y=density.data+stride*out;
                sparse_multiply(workspace,slab[t].direct,m,false,false,dm.data,y);
            }
        }
        if (std::find(support.begin(), support.end(), 0) == support.end()) support.clear();
    }

    /// One density's q-independent A_R blocks and accumulated derivatives.
    struct GramSlab
    {
        Buffer overlaps;
        Buffer adjoints;
        size_t stride = 0;
    };

    /// Accumulate A_R = sum_S (XD)_{R+S} X_S^H into a cleared block.
    void build_overlap(int r, double* block)
    {
        for (int t = 0; t < mesh.count; ++t)
        {
            const int source = add(r, t);
            const double* y = density.data + stride * source;
            sparse_multiply(workspace, all[t].adjoint, rows, false, true, y, block);
        }
    }

    /// Apply the adjoint of the sparse product to a single translation.
    void back_project(int r, const double* derivative)
    {
        for (int t = 0; t < mesh.count; ++t)
        {
            const int target = add(r, t);
            double* u = adjoint.data + stride * target;
            sparse_multiply(workspace, all[t].direct, rows, true, true, derivative, u);
        }
    }

    /// Cache only real slabs small enough to leave room for the fit and quadrature.
    void cache_overlaps(GramSlab& cache, size_t available)
    {
        constexpr size_t max_words = size_t(32) << 20;
        constexpr size_t minimum_free = size_t(6) << 30;
        if (parts != 1 || !rows || available <= minimum_free) return;
        const size_t length = checked_product(rows, n);
        if (length > max_words / mesh.count) return;
        const size_t words = length * mesh.count;
        cache.stride = length;
        zero_buffer(cache.overlaps, words);
        zero_buffer(cache.adjoints, words);
        for (int r = 0; r < mesh.count; ++r)
        {
            double* block = cache.overlaps.data + r * length;
            build_overlap(r, block);
        }
    }

    template<class T>
    void overlap(int q,bool paired,std::vector<T>& gram,Row& scale,const Row* diagonal,
                 const Parallel::ParaWorld& group, GramSlab& cache)
    {
        const bool reverse=diagonal!=nullptr;
        const size_t elements=size_t(rows)*n;
        const bool complex_q=sizeof(T)==sizeof(Complex);
        const bool complex_density=parts==2;
        Buffer a;
        Buffer gq;
        Buffer origin;
        Buffer norm;
        const size_t words=elements*(sizeof(T)/sizeof(double));
        zero_buffer(gq,words);
        T* projected=reinterpret_cast<T*>(gq.data);
        if (reverse)
        {
            distributed::upload(projected,gram.data(),elements);
            origin.load(*diagonal);
        }
        else zero_buffer(norm,n);
        for (int r=0; rows && r<mesh.count; ++r)
        {
            const size_t length=elements*parts;
            double* block = nullptr;
            if (cache.stride)
            {
                block = cache.overlaps.data + r * cache.stride;
                if (reverse)
                {
                    // project_overlap differentiates in place. Preserve A_R for later q.
                    a.reserve(length);
                    const size_t bytes = length * sizeof(double);
                    distributed::check(cudaMemcpyAsync(a.data, block, bytes, cudaMemcpyDeviceToDevice), "overlap copy");
                    block = a.data;
                }
            }
            else
            {
                zero_buffer(a, length);
                block = a.data;
                build_overlap(r, block);
            }
            const Complex phase=reverse ? mesh.inverse_weight(q,r,paired) : mesh.phases[size_t(q)*mesh.count+r];
            const double re=phase.real();
            const double im=phase.imag();
            project_overlap(rows,n,r,ids.data,block,gq.data,origin.data,norm.data,re,im,complex_density,complex_q,reverse);
            if (!reverse) continue;
            if (cache.stride)
            {
                const int count = dimension(length);
                const double one = 1.;
                double* accum = cache.adjoints.data + r * cache.stride;
                distributed::check(cublasDaxpy(library.handle, count, &one, block, 1, accum, 1), "Gram adjoints");
            }
            else back_project(r, block);
        }
        if (!reverse)
        {
            scale.resize(n);
            distributed::download(scale.data(),norm.data,n);
            Parallel::reduce_all(scale.data(),n,group);
            gram.resize(elements);
            distributed::download(gram.data(),projected,elements);
        }
    }

    template<class T>
    void hamiltonian(int r,std::vector<T>& h)
    {
        const size_t elements=size_t(m)*m;
        const size_t words=elements*parts;
        Buffer out;
        zero_buffer(out,words);
        for (int t=0; rows && t<mesh.count; ++t)
        {
            const int source=add(r,t);
            const double* u=adjoint.data+stride*source;
            sparse_multiply(workspace,slab[t].adjoint,m,true,false,u,out.data);
        }
        const T* values=reinterpret_cast<const T*>(out.data);
        h.resize(elements);
        distributed::download(h.data(),values,elements);
    }

    template<class T>
    void differentiate(const SpinDensity& d,int rank,int size,MPI_Comm comm)
    {
        const size_t words=checked_product(stride,mesh.count);
        zero_buffer(density,words);
        Buffer dm;
        const T four=4.;
        const T one=1.;
        const cudaDataType type=parts==1 ? CUDA_R_64F : CUDA_C_64F;
        for (int r=0; r<mesh.count; ++r)
        {
            d.upload(r,rank,size,comm,dm);
            if (!rows) continue;
            for (int t=0; t<mesh.count; ++t)
            {
                const int target=add(r,t);
                const double* src=adjoint.data+stride*t;
                double* dst=density.data+stride*target;
                distributed::check(cublasGemmEx(library.handle,CUBLAS_OP_N,CUBLAS_OP_N,rows,m,m,
                                                &four,src,type,rows,dm.data,type,m,&one,dst,type,rows,
                                                CUBLAS_COMPUTE_64F,CUBLAS_GEMM_DEFAULT),"Bloch sample derivative");
            }
        }
    }
};
}
#endif
