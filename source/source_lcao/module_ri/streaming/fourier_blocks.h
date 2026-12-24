#ifndef RIRS_FOURIER_BLOCKS_H
#define RIRS_FOURIER_BLOCKS_H

#include "distributed_matrix.h"
#include "gamma_waves.h"
#include "fourier_modes.h"
#include "grid_plan.h"
#include <dlfcn.h>
#include <functional>

namespace rirs
{
namespace distributed
{
inline Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                          int rank, int size, const Row* adjoint)
{
    const int p = g.aux.back();
    const int nc = size / 2;
    const int rows = local_count(p, rank / nc, 2);
    const int cols = local_count(p, rank % nc, nc);
    const Points& dirs = pack.waves.vectors;
    const int nf = 3*centers.size();
    const int stride = pack.stride();
    TranslationGrid grid;
    const bool anchored = grid_plan().anchored;
    const bool translated = !std::getenv("RIRS_FOURIER_DIRECT") && translation_sites(g, grid, anchored) && grid.cells >= size;
    if (adjoint && adjoint->size() != size_t(rows) * cols) throw std::invalid_argument("Fourier adjoint shape");
    // Translated modes reduce across all ranks. Only a direct projection
    // can skip empty tiles without dropping a collective.
    if (!translated && (!rows || !cols))
    {
        const size_t entries = adjoint ? nf + (pack.strain ? 9 : 0) : 0;
        return Row(entries);
    }
    const double begin = grid_seconds();
    const std::function<void(Row&,const Point&,int,int)> describe = [&](Row& descriptors, const Point& c, int a, int l) {
        const int h = pack.initial[g.type[a]] + l;
        descriptors.insert(descriptors.end(), {c.x, c.y, c.z, M_PI * pack.harmonics[h].l / 2,
                                               double(h), double(a)});
    };
    void* library = dlopen(std::getenv("RIRS_LIB"), RTLD_NOW);
    if (!library) throw std::runtime_error(dlerror());
    cublasHandle_t h;
    check(cublasCreate(&h), "Fourier cuBLAS");
    if (translated)
    {
        FourierModes modes(g, centers, grid, pack.waves.indices, rank, size, describe);
        Row result = project_modes(g, grid, modes, library, h, rank, size, stride, adjoint, pack);
        check(cublasDestroy(h), "Fourier handle");
        dlclose(library);
        return result;
    }
    Buffer rowmap;
    Buffer colmap;
    for (int axis = 0; axis < 2; ++axis)
    {
        Row descriptors;
        const int count = axis ? cols : rows;
        const int process = axis ? rank % nc : rank / nc;
        const int processes = axis ? nc : 2;
        for (int i = 0; i < count; ++i)
        {
            const int id = global_index(i, process, processes);
            const int a = std::upper_bound(g.aux.begin(), g.aux.end(), id) - g.aux.begin() - 1;
            describe(descriptors, centers[a], a, id - g.aux[a]);
        }
        (axis ? colmap : rowmap).load(descriptors);
    }
    typedef void (*Block)(cublasHandle_t, int, int, int, int, const double*, const double*,
                          const double*, double*, double*, double*, double*, double*, bool, int);
    Block run = reinterpret_cast<Block>(dlsym(library, "gamma_block"));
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
    if (adjoint)
    {
        back.reserve(size_t(2) * chunk * rows);
        metric.load(*adjoint);
        result.resize(nf+(pack.strain ? 9 : 0));
        gradient.load(result);
    }
    else metric.reserve(size_t(rows) * cols);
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
        result.resize(size_t(rows) * cols);
        download(result.data(), metric.data, result.size());
    }
    check(cublasDestroy(h), "Fourier handle");
    dlclose(library);
    return result;
}
}
}
#endif
