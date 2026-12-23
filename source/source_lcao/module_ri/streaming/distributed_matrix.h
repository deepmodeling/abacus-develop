#ifndef RIRS_DISTRIBUTED_MATRIX_H
#define RIRS_DISTRIBUTED_MATRIX_H

#include "gpu.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_hsolver/kernels/cublasmp_context.h"
#include <sstream>

namespace rirs
{
namespace distributed
{
constexpr int block = 512;
constexpr int sample_block = 128;
constexpr int stripe = 2048;

inline bool supports_grid(int n,int p,int ranks)
{
    return (ranks==4 || ranks==8) && n>0 && p>0;
}

inline int local_count(int n, int rank, int ranks)
{
    const int zero = 0;
    return numroc_(&n, &block, &rank, &zero, &ranks);
}

inline int global_index(int local, int rank, int ranks)
{
    return (local / block * ranks + rank) * block + local % block;
}

inline std::vector<int> sampling_rows(int n, int rank, int size)
{
    const int zero = 0;
    const int count = numroc_(&n, &sample_block, &rank, &zero, &size);
    std::vector<int> rows(count);
    for (int i = 0; i < count; ++i)
    {
        rows[i] = (i / sample_block * size + rank) * sample_block + i % sample_block;
    }
    return rows;
}

inline void check(int code, const char* operation)
{
    if (code)
    {
        std::fprintf(stderr, "RI-RS %s failed with status %d\n", operation, code);
        std::fflush(stderr);
        std::exit(EXIT_FAILURE);
    }
}

inline void upload(double* device, const double* host, size_t elements)
{
    if (!elements) return;
    check(cudaMemcpy(device, host, elements * sizeof(double), cudaMemcpyHostToDevice), "upload");
}

inline void download(double* host, const double* device, size_t elements)
{
    if (!elements) return;
    check(cudaMemcpy(host, device, elements * sizeof(double), cudaMemcpyDeviceToHost), "download");
}

struct Grid
{
    int rank;
    int size;
    int nr;
    int nc;
    int ir;
    int ic;
    int cyclic;
    int slabs;
    CublasMpResources handles;

    Grid(int process, int ranks) : rank(process), size(ranks)
    {
        int world_rank;
        int world_size;
        BlacsConnector::pinfo(world_rank, world_size);
        if (rank != world_rank || size != world_size || (size != 4 && size != 8))
        {
            throw std::invalid_argument("RI-RS distributed Gamma requires a 4 or 8 rank world grid");
        }
        nr = 2;
        nc = size / nr;
        ir = rank / nc;
        ic = rank % nc;
        char order[] = "R";
        BlacsConnector::get(-1, 0, cyclic);
        BlacsConnector::get(-1, 0, slabs);
        Cblacs_gridinit(&cyclic, order, nr, nc);
        Cblacs_gridinit(&slabs, order, size, 1);
        int device;
        check(cudaGetDevice(&device), "current CUDA device");
        int desc[9] = {1, cyclic, block, block, block, block, 0, 0, block};
        std::ostringstream log;
        init_cublasmp_resources(handles, device, desc, log);
    }
    Grid(const Grid&) = delete;
    Grid& operator=(const Grid&) = delete;
    ~Grid()
    {
        finalize_cublasmp_resources(handles);
        Cblacs_gridexit(slabs);
        Cblacs_gridexit(cyclic);
    }

    void sync() const
    {
        check(cudaStreamSynchronize(handles.stream), "distributed CUDA stream");
    }
};

struct Matrix
{
    Grid& grid;
    int m;
    int n;
    int rows;
    int cols;
    size_t elements;
    cublasMpMatrixDescriptor_t blas;
    cusolverMpMatrixDescriptor_t solver;
    Buffer storage;

    Matrix(Grid& g, int height, int width) : grid(g), m(height), n(width)
    {
        rows = local_count(m, g.ir, g.nr);
        cols = local_count(n, g.ic, g.nc);
        elements = size_t(rows) * cols;
        // Even an empty owner participates in the distributed operations.
        const int ld = std::max(1, rows);
        const size_t capacity = std::max<size_t>(1, elements);
        storage.reserve(capacity);
        check(cublasMpMatrixDescriptorCreate(m, n, block, block, 0, 0, ld, CUDA_R_64F,
                                             g.handles.cublasmp_grid, &blas), "BLAS descriptor");
        check(cusolverMpCreateMatrixDesc(&solver, g.handles.cusolvermp_grid, CUDA_R_64F,
                                         m, n, block, block, 0, 0, ld), "solver descriptor");
    }
    ~Matrix()
    {
        cublasMpMatrixDescriptorDestroy(blas);
        cusolverMpDestroyMatrixDesc(solver);
    }
    Matrix(const Matrix&) = delete;
    Matrix& operator=(const Matrix&) = delete;

    double* ptr() const { return storage.data; }
    int row(int i) const { return global_index(i, grid.ir, grid.nr); }
    int col(int j) const { return global_index(j, grid.ic, grid.nc); }

    void release() { storage.clear(); }

    void load(const Row& local)
    {
        if (elements != local.size()) throw std::invalid_argument("RI-RS local block size");
        storage.load(local);
    }

    void save(Row& local) const
    {
        local.resize(elements);
        download(local.data(), ptr(), elements);
    }

    // A stripe starts on both grids' block boundaries. Restarting descriptors
    // for each stripe also bounds the int products inside the redistribution.
    void redistribute(double* sample, bool to_device) const
    {
        const int zero = 0;
        const int ld = numroc_(&m, &sample_block, &grid.rank, &zero, &grid.size);
        const int panel = stripe / grid.nc;
        const size_t capacity = std::max<size_t>(1, size_t(rows) * panel);
        Row buffer(capacity);
        const int slab_ld = std::max(1, ld);
        const int tile_ld = std::max(1, rows);
        double empty = 0.;
        if (!ld) sample = &empty;
        int info;
        int from[9];
        int to[9];
        for (int first = 0; first < n; first += stripe)
        {
            const int count = std::min(stripe, n - first);
            const int columns = local_count(count, grid.ic, grid.nc);
            const size_t length = size_t(rows) * columns;
            double* slab = sample + size_t(first) * ld;
            double* tile = ptr() + size_t(first / grid.nc) * rows;
            ScalapackConnector::descinit(from, m, count, sample_block, block, 0, 0, grid.slabs, slab_ld, info);
            check(info, "row descriptor");
            ScalapackConnector::descinit(to, m, count, block, block, 0, 0, grid.cyclic, tile_ld, info);
            check(info, "block descriptor");
            if (to_device)
            {
                Cpxgemr2d(m, count, slab, 1, 1, from, buffer.data(), 1, 1, to, grid.cyclic);
                if (length) upload(tile, buffer.data(), length);
            }
            else
            {
                if (length) download(buffer.data(), tile, length);
                Cpxgemr2d(m, count, buffer.data(), 1, 1, to, slab, 1, 1, from, grid.cyclic);
            }
        }
    }

    // Keep host staging bounded when scaling or contracting distributed panels.
    template<class F>
    void transform(F operation) const
    {
        if (!elements) return;
        Row panel(size_t(rows) * block);
        for (int j = 0; j < cols; j += block)
        {
            const int width = std::min(block, cols - j);
            const size_t offset = size_t(j) * rows;
            const size_t length = size_t(width) * rows;
            download(panel.data(), ptr() + offset, length);
            operation(panel.data(), j, width);
            upload(ptr() + offset, panel.data(), length);
        }
    }
};
}
}
#endif
