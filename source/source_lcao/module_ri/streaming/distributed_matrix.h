#ifndef RIRS_DISTRIBUTED_MATRIX_H
#define RIRS_DISTRIBUTED_MATRIX_H

#include "gpu.h"
#include "process_grid.h"
#include "local_solver.h"
#include <memory>
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_global.h"
#include "source_base/module_parallel/para_mpi_func.h"
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
#include "source_hsolver/kernels/cublasmp_context.h"
#endif
#include <sstream>

extern "C" void Cfree_blacs_system_handle(int context);

namespace rirs
{
namespace distributed
{
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
constexpr bool mp_available = true;
#else
constexpr bool mp_available = false;
#endif

// Keep all sample owners. Without Mp, one BLACS tile places the dense
// operators on rank zero and GEMR2D redistributes their inputs and outputs.
inline ProcessGrid fit_layout(int rank, int size, int samples, int auxiliary)
{
    ProcessGrid shape(rank, size, samples, auxiliary);
    if (!mp_available && size > 1) shape.block = shape.local_block;
    return shape;
}

// Use ScaLAPACK's exact local shape, including the last partial tile.
inline int local_count(int n, int rank, int ranks, int block)
{
    const int zero = 0;
    return numroc_(&n, &block, &rank, &zero, &ranks);
}

inline void check(int code, const char* operation)
{
    if (code)
    {
        std::fprintf(stderr, "RI-RS %s failed with status %d\n", operation, code);
        std::fflush(stderr);
        Parallel_Global::abort_mpi(EXIT_FAILURE);
        std::abort();
    }
}

template<class T>
inline void upload(T* device, const T* host, size_t elements)
{
    if (!elements) return;
    const size_t bytes = checked_product(elements, sizeof(T));
    check(cudaMemcpy(device, host, bytes, cudaMemcpyHostToDevice), "upload");
}

template<class T>
inline void download(T* host, const T* device, size_t elements)
{
    if (!elements) return;
    const size_t bytes = checked_product(elements, sizeof(T));
    check(cudaMemcpy(host, device, bytes, cudaMemcpyDeviceToHost), "download");
}

// Own either local handles or the ABACUS Mp context for one matrix grid.
struct Grid : ProcessGrid
{
    const bool use_mp;
    const Parallel::ParaWorld domain;
    int cyclic = -1;
    int slabs = -1;
    cublasHandle_t blas = nullptr;
    std::unique_ptr<LocalSolver> solver;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    CublasMpResources handles;
#endif

    explicit Grid(const ProcessGrid& shape) : Grid(shape, mp_available && shape.size > 1) {}

    Grid(const ProcessGrid& shape, bool distributed)
        : Grid(shape, distributed, Parallel::ParaWorld::make_mpi("rirs", shape.comm)) {}

    Grid(const ProcessGrid& shape, bool distributed, const Parallel::ParaWorld& group)
        : ProcessGrid(shape), use_mp(distributed), domain(group)
    {
        if (rank != domain.rank() || size != domain.size())
            throw std::invalid_argument("RI-RS grid does not match its communicator");
        if (!mp_available && use_mp)
            throw std::invalid_argument("RI-RS Mp backend was explicitly requested but is unavailable");
        if (!use_mp && size > 1) block = local_block;
        if (!use_mp && !rank)
        {
            check(cublasCreate(&blas), "local cuBLAS");
            solver.reset(new LocalSolver);
            if (size == 1) return;
        }
        // Gridmap takes a column-major map of ranks in its system communicator.
        const int system = Csys2blacs_handle(comm);
        cyclic = system;
        slabs = system;
        std::vector<int> ranks(size);
        for (int i = 0; i < size; ++i) ranks[i % nc * nr + i / nc] = i;
        BlacsConnector::gridmap(cyclic, ranks.data(), nr, nr, nc);
        for (int i = 0; i < size; ++i) ranks[i] = i;
        BlacsConnector::gridmap(slabs, ranks.data(), size, size, 1);
        if (comm != MPI_COMM_WORLD) Cfree_blacs_system_handle(system);
        if (!use_mp) return;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        int device;
        check(cudaGetDevice(&device), "current CUDA device");
        int desc[9] = {1, cyclic, block, block, block, block, 0, 0, block};
        std::ostringstream log;
        init_cublasmp_resources(handles, device, desc, log, domain);
#endif
    }
    Grid(const Grid&) = delete;
    Grid& operator=(const Grid&) = delete;
    ~Grid()
    {
        if (blas) cublasDestroy(blas);
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (use_mp) finalize_cublasmp_resources(handles);
#endif
        if (slabs >= 0) Cblacs_gridexit(slabs);
        if (cyclic >= 0) Cblacs_gridexit(cyclic);
    }

    void sync() const
    {
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (use_mp) check(cudaStreamSynchronize(handles.stream), "distributed CUDA stream");
#endif
    }
};

// Column-major device tile with a non-null backing allocation for empty owners.
template<class T>
struct Tile
{
    static constexpr cudaDataType type = std::is_same<T, double>::value ? CUDA_R_64F : CUDA_C_64F;
    static constexpr cublasOperation_t adjoint = std::is_same<T, double>::value ? CUBLAS_OP_T : CUBLAS_OP_C;
    Grid& grid;
    int m;
    int n;
    int rows;
    int cols;
    size_t elements;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    cublasMpMatrixDescriptor_t blas = nullptr;
    cusolverMpMatrixDescriptor_t solver = nullptr;
#endif
    Buffer storage;

    Tile(Grid& g, int height, int width) : grid(g), m(height), n(width)
    {
        const int block = g.block;
        rows = local_count(m, g.ir, g.nr, block);
        cols = local_count(n, g.ic, g.nc, block);
        elements = size_t(rows) * cols;
        // Even an empty owner participates in the distributed operations.
        const int ld = std::max(1, rows);
        const size_t capacity = size_t(ld) * std::max(1, cols);
        const size_t words = checked_product(capacity, sizeof(T) / sizeof(double));
        storage.reserve(words);
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (!g.use_mp) return;
        check(cublasMpMatrixDescriptorCreate(m, n, block, block, 0, 0, ld, type,
                                             g.handles.cublasmp_grid, &blas), "BLAS descriptor");
        check(cusolverMpCreateMatrixDesc(&solver, g.handles.cusolvermp_grid, type,
                                         m, n, block, block, 0, 0, ld), "solver descriptor");
#endif
    }
    ~Tile()
    {
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (blas) cublasMpMatrixDescriptorDestroy(blas);
        if (solver) cusolverMpDestroyMatrixDesc(solver);
#endif
    }
    Tile(const Tile&) = delete;
    Tile& operator=(const Tile&) = delete;

    T* ptr() const { return reinterpret_cast<T*>(storage.data); }
    int row(int i) const { return grid.global(i, grid.ir, grid.nr); }
    int col(int j) const { return grid.global(j, grid.ic, grid.nc); }

    void release() { storage.clear(); }

    void load(const std::vector<T>& local)
    {
        if (elements != local.size()) throw std::invalid_argument("RI-RS local block size");
        upload(ptr(), local.data(), elements);
    }

    void save(std::vector<T>& local) const
    {
        local.resize(elements);
        download(local.data(), ptr(), elements);
    }

    // Restart each LP64 redistribution with its actual source column. A stripe
    // narrower than a block must end before ownership changes.
    void redistribute(T* sample, bool to_device) const
    {
        if (grid.size == 1)
        {
            if (to_device) upload(ptr(), sample, elements);
            else download(sample, ptr(), elements);
            return;
        }
        const int block = grid.block;
        const int ld = local_count(m, grid.rank, grid.size, grid.sample_block);
        const int slab_ld = std::max(1, ld);
        const int tile_ld = std::max(1, rows);
        std::vector<T> buffer;
        T empty = 0.;
        if (!ld) sample = &empty;
        int info;
        int from[9];
        int to[9];
        int offset = 0;
        for (int first = 0; first < n;)
        {
            const int count = grid.transfer_width(m, n, first);
            const int owner = first / block % grid.nc;
            const int next = local_count(first + count, grid.ic, grid.nc, block);
            const int columns = next - offset;
            const size_t length = size_t(rows) * columns;
            const size_t capacity = size_t(tile_ld) * std::max(1, columns);
            buffer.resize(capacity);
            T* slab = sample + size_t(first) * ld;
            T* tile = ptr() + size_t(offset) * rows;
            ScalapackConnector::descinit(from, m, count, grid.sample_block, block, 0, 0, grid.slabs, slab_ld, info);
            check(info, "row descriptor");
            ScalapackConnector::descinit(to, m, count, block, block, 0, owner, grid.cyclic, tile_ld, info);
            check(info, "block descriptor");
            if (to_device)
            {
                Cpxgemr2d(m, count, slab, 1, 1, from, buffer.data(), 1, 1, to, grid.cyclic);
                upload(tile, buffer.data(), length);
            }
            else
            {
                download(buffer.data(), tile, length);
                Cpxgemr2d(m, count, buffer.data(), 1, 1, to, slab, 1, 1, from, grid.cyclic);
            }
            offset = next;
            first += count;
        }
        // An empty owner can leave GEMR2D while peers still need MPI progress.
        Parallel::barrier(grid.domain);
    }

    // Keep host staging bounded when scaling or contracting distributed panels.
    template<class F>
    void transform(F operation) const
    {
        if (!elements) return;
        const int block = grid.panel_width(cols);
        std::vector<T> panel(size_t(rows) * block);
        for (int j = 0; j < cols;)
        {
            const int width = std::min(block, cols - j);
            const size_t offset = size_t(j) * rows;
            const size_t length = size_t(width) * rows;
            download(panel.data(), ptr() + offset, length);
            operation(panel.data(), j, width);
            upload(ptr() + offset, panel.data(), length);
            j += width;
        }
    }
};
using Matrix = Tile<double>;
}
}
#endif
