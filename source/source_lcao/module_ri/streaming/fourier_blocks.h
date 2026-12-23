#ifndef RIRS_FOURIER_BLOCKS_H
#define RIRS_FOURIER_BLOCKS_H

#include "distributed_matrix.h"
#include "fourier_modes.h"
#include "source_base/ylm.h"
#include "source_base/math_sphbes.h"
#include <functional>
#include <dlfcn.h>

namespace rirs
{
namespace distributed
{
// The radial integral depends on |G| and species, not on the atom.
// Each occupied shell is computed once; the communication buffer is
// bounded by 2048 shells, including for the rectangular supercell.
inline void share_radial(std::vector<Row>& radial, const std::vector<unsigned char>& present)
{
    int shells = radial[0].size();
    Parallel_Reduce::reduce_max(shells);
    Row packet;
    for (size_t first = 0; first < radial.size(); first += stripe)
    {
        const size_t end = std::min(radial.size(), first + stripe);
        const int occupied = std::count(present.begin() + first, present.begin() + end, 1);
        if (!occupied) continue;
        packet.assign(size_t(occupied) * shells, 0.);
        size_t offset = 0;
        for (size_t j = first; j < end; ++j)
        {
            if (!present[j]) continue;
            if (!radial[j].empty())
            {
                std::copy(radial[j].begin(), radial[j].end(), packet.begin() + offset);
            }
            offset += shells;
        }
        Parallel_Reduce::reduce_all(packet.data(), occupied * shells);
        offset = 0;
        for (size_t j = first; j < end; ++j)
        {
            if (!present[j]) continue;
            radial[j].assign(packet.begin() + offset, packet.begin() + offset + shells);
            offset += shells;
        }
    }
}

struct Harmonic
{
    int l;
    int lm;
    int radial;
};

template<class Basis>
Row fourier_blocks(const Basis& basis, const Geometry& g, const Points& centers, const Points& dirs,
                   const std::vector<int>& index, const std::vector<Row>& radial, double step,
                   double omega, double volume, int rank, int size, const Row* adjoint, int sx, int sy, int sz)
{
    const int p = g.aux.back();
    const int nc = size / 2;
    const int rows = local_count(p, rank / nc, 2);
    const int cols = local_count(p, rank % nc, nc);
    std::vector<Harmonic> harmonics;
    std::vector<int> initial;
    int shell = 0;
    for (size_t t = 0; t < basis.size(); ++t)
    {
        initial.push_back(harmonics.size());
        for (int l = 0; l < int(basis[t].size()); ++l)
        {
            for (size_t f = 0; f < basis[t][l].size(); ++f, ++shell)
            {
                for (int j = 0; j <= 2 * l; ++j)
                {
                    harmonics.push_back({l, l * l + j, shell});
                }
            }
        }
    }
    const std::function<void(Row&, const Point&, int, int)> describe = [&](Row& descriptors, const Point& c, int a, int l) {
        const int h = initial[g.type[a]] + l;
        descriptors.insert(descriptors.end(), {c.x, c.y, c.z, M_PI * harmonics[h].l / 2,
                                               double(h), double(a)});
    };
    const std::function<void(double*, size_t)> pack = [&](double* out, size_t k) {
        const int s = index[k];
        const Point& d = dirs[k];
        out[0] = step * d.x;
        out[1] = step * d.y;
        out[2] = step * d.z;
        const double q = step * step * s;
        const double weight = std::sqrt(q ? -4 * M_PI * std::expm1(-q / (4 * omega * omega)) / q
                                           : M_PI / (omega * omega));
        const double normalization = std::sqrt((s ? 2. : 1.) / volume);
        ModuleBase::matrix y(121, 1);
        Point unit = s ? d : Point(0, 0, 1);
        ModuleBase::YlmReal::Ylm_Real(121, 1, &unit, y);
        for (size_t j = 0; j < harmonics.size(); ++j)
        {
            const Harmonic& f = harmonics[j];
            out[j + 3] = radial[s][f.radial] * normalization * y(f.lm, 0) * weight;
        }
    };
    void* library = dlopen(std::getenv("RIRS_LIB"), RTLD_NOW);
    if (!library) throw std::runtime_error(dlerror());
    cublasHandle_t h;
    check(cublasCreate(&h), "Fourier cuBLAS");
    const int stride = 3 + harmonics.size();
    TranslationGrid grid;
    if (!std::getenv("RIRS_FOURIER_DIRECT") && translation_sites(g, grid) && grid.cells >= size)
    {
        FourierModes modes(g, centers, grid, dirs, sx, sy, sz, rank, size, describe);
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
                          const double*, double*, double*, double*, double*, double*, bool);
    Block run = reinterpret_cast<Block>(dlsym(library, "fourier_block"));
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
        if (adjoint->size() != size_t(rows) * cols) throw std::invalid_argument("Fourier adjoint shape");
        back.reserve(size_t(2) * chunk * rows);
        metric.load(*adjoint);
        result.resize(3 * centers.size());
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
        run(h, rows, cols, count, stride, waves.data, rowmap.data, colmap.data, left.data, right.data,
            metric.data, back.data, gradient.data, first == 0);
    }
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
