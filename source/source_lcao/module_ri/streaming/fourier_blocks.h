#ifndef RIRS_FOURIER_BLOCKS_H
#define RIRS_FOURIER_BLOCKS_H

#include "distributed_matrix.h"
#include "gamma_waves.h"
#include "fourier_modes.h"
#include "grid_plan.h"
#include "quadrature_library.h"
#include <dlfcn.h>
#include <functional>

namespace rirs
{
namespace distributed
{
template<class T>
Row project_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                          const ProcessGrid& shape, const std::vector<T>* adjoint, std::vector<T>& projected)
{
    const int p = g.aux.back();
    const int rank = shape.rank;
    const int rows = local_count(p, shape.ir, shape.nr, shape.block);
    const int cols = local_count(p, shape.ic, shape.nc, shape.block);
    const Points& dirs = pack.waves.vectors;
    const int nf = dimension(3*centers.size());
    const int stride = pack.stride();
    if (adjoint && adjoint->size() != size_t(rows) * cols) throw std::invalid_argument("Fourier adjoint shape");
    // Translated modes reduce across all ranks. Only a direct projection
    // can skip empty tiles without dropping a collective.
    if (!rows || !cols)
    {
        const size_t entries = adjoint ? size_t(nf) + (pack.strain ? 9 : 0) : 0;
        return Row(entries);
    }
    const double begin = grid_seconds();
    const std::function<void(Row&,const Point&,int,int)> describe = [&](Row& descriptors, const Point& c, int a, int l) {
        const int h = pack.initial[g.type[a]] + l;
        descriptors.insert(descriptors.end(), {c.x, c.y, c.z, M_PI * pack.harmonics[h].l / 2,
                                               double(h), double(a)});
    };
    QuadratureLibrary workspace;
    workspace.open(std::getenv("RIRS_LIB"));
    void* library = workspace.lib.get();
    cublasHandle_t h = workspace.handle;
    Buffer rowmap;
    Buffer colmap;
    for (int axis = 0; axis < 2; ++axis)
    {
        Row descriptors;
        const int count = axis ? cols : rows;
        const int process = axis ? shape.ic : shape.ir;
        const int processes = axis ? shape.nc : shape.nr;
        for (int i = 0; i < count; ++i)
        {
            const int id = shape.global(i, process, processes);
            const int a = std::upper_bound(g.aux.begin(), g.aux.end(), id) - g.aux.begin() - 1;
            describe(descriptors, centers[a], a, id - g.aux[a]);
        }
        (axis ? colmap : rowmap).load(descriptors);
    }
    typedef void (*Block)(cublasHandle_t, int, int, int, int, const double*, const double*,
                          const double*, double*, double*, double*, double*, double*, bool, int);
    const char* symbol = std::is_same<T, double>::value ? "gamma_block" : "transfer_block";
    Block run = reinterpret_cast<Block>(dlsym(library, symbol));
    if (!run) throw std::runtime_error(dlerror());
    const int chunk = 1024;
    Buffer left;
    Buffer right;
    Buffer metric;
    Buffer waves;
    Buffer back;
    Buffer gradient;
    left.reserve(size_t(2) * chunk * rows);
    right.reserve(size_t(2) * chunk * cols);
    Row result;
    const size_t elements = size_t(rows) * cols;
    const size_t words = elements * (sizeof(T) / sizeof(double));
    metric.reserve(words);
    T* values = reinterpret_cast<T*>(metric.data);
    if (adjoint)
    {
        back.reserve(size_t(2) * chunk * rows);
        upload(values, adjoint->data(), elements);
        result.resize(size_t(nf) + (pack.strain ? 9 : 0));
        gradient.load(result);
    }
    Row packet;
    for (size_t first = 0; first < dirs.size(); first += chunk)
    {
        const int count = std::min<size_t>(chunk, dirs.size() - first);
        packet.resize(size_t(count) * stride);
        #pragma omp parallel for
        for (int k = 0; k < count; ++k)
        {
            pack(packet.data() + size_t(k) * stride, first + k);
        }
        waves.load(packet);
        const bool first_block=first==0;
        const int strain_offset=pack.strain ? nf : 0;
        run(h, rows, cols, count, stride, waves.data, rowmap.data, colmap.data, left.data, right.data,
            metric.data, back.data, gradient.data, first_block, strain_offset);
    }
    std::printf("FOURIER_DIRECT,%d,%d,%d,%d,%d,%.9g\n",rank,rows,cols,int(adjoint!=nullptr),
                int(pack.strain),grid_seconds()-begin);
    if (adjoint) download(result.data(), gradient.data, result.size());
    else
    {
        projected.resize(elements);
        download(projected.data(), values, elements);
    }
    return result;
}

template<class T>
Row transfer_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                          const ProcessGrid& shape, const std::vector<T>* adjoint, const Point& transfer,
                          std::vector<T>& metric)
{
    const int p = g.aux.back();
    const int rank = shape.rank;
    const int size = shape.size;
    const int rows = local_count(p, shape.ir, shape.nr, shape.block);
    const int cols = local_count(p, shape.ic, shape.nc, shape.block);
    const int stride = pack.stride();
    TranslationGrid grid;
    const bool anchored = grid_plan().anchored;
    const bool translated = !std::getenv("RIRS_FOURIER_DIRECT") && translation_sites(g, grid, anchored) && grid.cells >= size;
    if (adjoint && adjoint->size() != size_t(rows) * cols) throw std::invalid_argument("Fourier adjoint shape");
    if (!translated) return project_blocks(g, centers, pack, shape, adjoint, metric);
    const std::function<void(Row&,const Point&,int,int)> describe = [&](Row& descriptors, const Point& c, int a, int l) {
        const int h = pack.initial[g.type[a]] + l;
        descriptors.insert(descriptors.end(), {c.x, c.y, c.z, M_PI * pack.harmonics[h].l / 2,
                                               double(h), double(a)});
    };
    QuadratureLibrary workspace;
    workspace.open(std::getenv("RIRS_LIB"));
    void* library = workspace.lib.get();
    cublasHandle_t h = workspace.handle;
    FourierModes modes(g, centers, grid, pack.waves.indices, rank, size, describe, transfer);
    return project_modes(g, grid, modes, library, h, shape, stride, adjoint, pack, metric);
}

inline Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                          const ProcessGrid& shape, const Row* adjoint)
{
    const Point gamma;
    Row metric;
    Row response = transfer_blocks(g, centers, pack, shape, adjoint, gamma, metric);
    if (adjoint) return response;
    return metric;
}
}
}
#endif
