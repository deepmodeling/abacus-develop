#ifndef RIRS_FOURIER_MODES_H
#define RIRS_FOURIER_MODES_H

#include "distributed_matrix.h"
#include "matrix_collective.h"
#include "translations.h"
#include "grid_plan.h"
#include "gamma_waves.h"
#include <dlfcn.h>

namespace rirs
{
namespace distributed
{
inline int periodic_index(int i, int j, int k, const TranslationGrid& grid)
{
    int (*mod)(int,int) = [](int v, int n) { const int r = v % n; return r < 0 ? r + n : r; };
    return mod(i, grid.nx) + grid.nx * (mod(j, grid.ny) + grid.ny * mod(k, grid.nz));
}

// A reciprocal wave changes by a constant phase under a lattice translation.
// Its three residues identify the phase for every pair of primitive cells.
struct FourierModes
{
    std::vector<int> offset;
    std::vector<int> cell;
    std::vector<int> modes;
    std::vector<std::vector<size_t>> waves;
    Row orbitals;
    Row phase;
    Row quadrature;
    std::vector<Complex> twist;
    int channels = 0;

    template<class Describe>
    FourierModes(const Geometry& g, const Points& centers, const TranslationGrid& grid,
                 const std::vector<ReciprocalSphere::Index>& indices, int rank, int size, Describe describe, const Point& transfer)
    {
        offset.resize(centers.size());
        cell = grid.cell;
        std::vector<int> base(grid.sublattices.size(), -1);
        for (int a = 0; a < int(cell.size()); ++a)
        {
            const int family = grid.family[a];
            Point origin = centers[a];
            if (family < 0) cell[a] = 0;
            else
            {
                if (base[family] >= 0)
                {
                    offset[a] = base[family];
                    continue;
                }
                base[family] = channels;
                const Row& r = grid.sublattices[family].origin;
                origin = Point(r[0], r[1], r[2]);
            }
            offset[a] = channels;
            for (int l = 0; l < g.naux(a); ++l) describe(orbitals, origin, a, l);
            channels += g.naux(a);
        }
        for (size_t q = rank; q < size_t(grid.cells); q += size) modes.push_back(q);
        waves.resize(modes.size());
        for (size_t i = 0; i < indices.size(); ++i)
        {
            const ReciprocalSphere::Index& d = indices[i];
            const int q = periodic_index(d[0],d[1],d[2],grid);
            if (q % size == rank) waves[q / size].push_back(i);
        }
        if (transfer.norm2()) twist.resize(grid.cells);
        for (int r = 0; r < grid.cells; ++r)
        {
            if (!twist.empty())
            {
                const double turns = transfer.x * (r % grid.nx) / grid.nx
                                   + transfer.y * (r / grid.nx % grid.ny) / grid.ny
                                   + transfer.z * (r / (grid.nx * grid.ny)) / grid.nz;
                const double angle = 2 * M_PI * turns;
                twist[r] = std::polar(1., angle);
            }
            for (int q : modes)
            {
                const double dot = double(q % grid.nx) * (r % grid.nx) / grid.nx
                                   + double(q / grid.nx % grid.ny) * (r / grid.nx % grid.ny) / grid.ny
                                   + double(q / (grid.nx * grid.ny)) * (r / (grid.nx * grid.ny)) / grid.nz;
                phase.push_back(std::cos(2 * M_PI * dot));
                phase.push_back(std::sin(2 * M_PI * dot));
                if (!twist.empty())
                {
                    quadrature.push_back(phase.back());
                    quadrature.push_back(-phase[phase.size()-2]);
                }
            }
        }
    }
};

struct OrbitalRange
{
    int begin;
    int count;
    int channel;
};

inline std::vector<std::vector<OrbitalRange>> orbital_ranges(const Geometry& g, const FourierModes& modes,
                                                            int process, int processes, const ProcessGrid& shape)
{
    std::vector<std::vector<OrbitalRange>> result(g.type.size());
    const int block = shape.block;
    const int length = local_count(g.aux.back(), process, processes, block);
    for (int first = 0; first < length;)
    {
        const int orbital = shape.global(first, process, processes);
        const int atom = std::upper_bound(g.aux.begin(), g.aux.end(), orbital) - g.aux.begin() - 1;
        const int count = std::min(g.aux[atom + 1] - orbital, block - first % block);
        result[atom].push_back({first, count, modes.offset[atom] + orbital - g.aux[atom]});
        first += count;
    }
    return result;
}

// Transform the orbital-pair axis without narrowing the leading dimensions.
inline void project_pairs(cublasHandle_t handle, cublasOperation_t op, size_t pairs, int cols, int inner,
                          const double* source, const double* phase, int stride, double beta, double* target)
{
    const double one = 1.;
    if (pairs <= INT_MAX)
    {
        const int rows = static_cast<int>(pairs);
        check(cublasDgemm(handle, CUBLAS_OP_N, op, rows, cols, inner, &one, source, rows,
                          phase, stride, &beta, target, rows), "Fourier translation");
        return;
    }
#if CUDART_VERSION >= 12000
    check(cublasDgemm_64(handle, CUBLAS_OP_N, op, pairs, cols, inner, &one, source, pairs,
                         phase, stride, &beta, target, pairs), "wide Fourier translation");
#else
    // CUDA 11 has 64-bit pointer offsets but only LP64 GEMM dimensions.
    matrix_chunks(pairs, 1, [&](size_t start, int rows) {
        for (int k = 0; k < inner; ++k)
        {
            const double scale = k ? 1. : beta;
            const double* left = source + size_t(k)*pairs + start;
            for (int j = 0; j < cols; ++j)
            {
                const size_t index = op == CUBLAS_OP_N ? k + size_t(j)*stride : j + size_t(k)*stride;
                double* out = target + size_t(j)*pairs + start;
                check(cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, 1, 1, &one, left, rows,
                                  phase + index, 1, &scale, out, rows), "Fourier translation column");
            }
        }
    });
#endif
}

inline void mode_value(double& element, const Complex& value) { element = value.real(); }
inline void mode_value(Complex& element, const Complex& value) { element = value; }

// Keep the derivatives in the compressed translation basis. Contract each
// local metric block immediately, before accepting another shift panel.
template<class T>
Row assemble_modes(const Geometry& g, const TranslationGrid& grid, const FourierModes& modes,
                   cublasHandle_t handle, Buffer& coefficients, const ProcessGrid& shape,
                   const std::vector<T>* adjoint, bool transpose, Buffer& panel, std::vector<T>& metric)
{
    const int rows = local_count(g.aux.back(), shape.ir, shape.nr, shape.block);
    const int cols = local_count(g.aux.back(), shape.ic, shape.nc, shape.block);
    const int nat = g.type.size();
    const int channels = modes.channels;
    const size_t pairs = size_t(channels) * channels;
    const int width = dimension(2 * modes.modes.size());
    const int plane = grid.nx * grid.ny;
    const std::vector<std::vector<OrbitalRange>> left = orbital_ranges(g, modes, shape.ir, shape.nr, shape);
    const std::vector<std::vector<OrbitalRange>> right = orbital_ranges(g, modes, shape.ic, shape.nc, shape);
    std::vector<int> shifts(size_t(nat) * nat);
    for (int a = 0; a < nat; ++a)
    {
        for (int b = 0; b < nat; ++b)
        {
            const int x = modes.cell[a];
            const int y = modes.cell[b];
            shifts[size_t(a)*nat + b] = periodic_index(x % grid.nx - y % grid.nx,
                x / grid.nx % grid.ny - y / grid.nx % grid.ny, x / plane - y / plane, grid);
        }
    }
    if (adjoint && adjoint->size() != size_t(rows) * cols)
        throw std::invalid_argument("compressed Fourier adjoint shape");
    Row result;
    if (adjoint) result.resize(size_t(3) * nat);
    else metric.resize(size_t(rows) * cols);
    const bool shifted = !modes.twist.empty();
    std::vector<Complex> twist(size_t(nat) * nat, 1.);
    if (shifted)
        for (int a=0; a<nat; ++a)
            for (int b=0; b<nat; ++b)
                twist[size_t(a)*nat+b]=modes.twist[modes.cell[a]]*std::conj(modes.twist[modes.cell[b]]);
    Buffer phase;
    phase.load(modes.phase);
    Buffer quadrature;
    if (shifted) quadrature.load(modes.quadrature);
    constexpr int tile = 4;
    panel.reserve(size_t(tile) * pairs);
    Row host(size_t(tile) * pairs);
    Row imag(shifted ? host.size() : 0);
    const int first_axis = transpose ? 3 : 0;
    const int end_axis = transpose ? 4 : (adjoint ? 3 : 1);
    for (int axis = first_axis; axis < end_axis; ++axis)
    {
        for (size_t offset = 0; offset < size_t(grid.cells); offset += tile)
        {
            const int first = static_cast<int>(offset);
            const int count = std::min(tile, grid.cells - first);
            // Transpose the shift projection before processing the waves.
            // Each rank contributes only its local 2D blocks.
            if (transpose)
            {
                std::fill_n(host.data(),size_t(count)*pairs,0.);
                if (shifted) std::fill_n(imag.data(),size_t(count)*pairs,0.);
                #pragma omp parallel for schedule(dynamic)
                for (int shift=0; shift<count; ++shift)
                    for (int a=0; a<nat; ++a)
                        for (int b=0; b<nat; ++b)
                        {
                            if (shifts[size_t(a)*nat+b]!=first+shift) continue;
                            for (const OrbitalRange& u:left[a])
                                for (const OrbitalRange& v:right[b])
                                    for (int j=0; j<v.count; ++j)
                                    {
                                        const size_t pos = u.begin+size_t(v.begin+j)*rows;
                                        double* out = host.data()+size_t(shift)*pairs
                                                      +u.channel+size_t(v.channel+j)*channels;
                                        const Complex factor=std::conj(twist[size_t(a)*nat+b]);
                                        for (int i=0; i<u.count; ++i)
                                        {
                                            const Complex entry=(*adjoint)[pos+i]*factor;
                                            out[i]+=entry.real();
                                            if (shifted) imag[out-host.data()+i]+=entry.imag();
                                        }
                                    }
                        }
                sum_matrix(host.data(),count*pairs,shape.comm);
                upload(panel.data,host.data(),size_t(count)*pairs);
                const double beta = first ? 1. : 0.;
                const double* phases = phase.data + size_t(first)*width;
                project_pairs(handle,CUBLAS_OP_T,pairs,width,count,panel.data,phases,width,beta,coefficients.data);
                if (shifted)
                {
                    sum_matrix(imag.data(),count*pairs,shape.comm);
                    upload(panel.data,imag.data(),size_t(count)*pairs);
                    const double* rotations = quadrature.data + size_t(first)*width;
                    project_pairs(handle,CUBLAS_OP_T,pairs,width,count,panel.data,rotations,width,1.,coefficients.data);
                }
                continue;
            }
            const double* source = coefficients.data + size_t(axis)*width*pairs;
            const double* phases = phase.data + size_t(first)*width;
            project_pairs(handle,CUBLAS_OP_N,pairs,count,width,source,phases,width,0.,panel.data);
            download(host.data(), panel.data, size_t(count) * pairs);
            sum_matrix(host.data(), count * pairs,shape.comm);
            if (shifted)
            {
                const double* rotations = quadrature.data + size_t(first)*width;
                project_pairs(handle,CUBLAS_OP_N,pairs,count,width,source,rotations,width,0.,panel.data);
                download(imag.data(),panel.data,size_t(count)*pairs);
                sum_matrix(imag.data(),count*pairs,shape.comm);
            }
            #pragma omp parallel for schedule(dynamic)
            for (int a = 0; a < nat; ++a)
            {
                if (left[a].empty()) continue;
                double sum = 0.;
                for (int b = 0; b < nat; ++b)
                {
                    const int shift = shifts[size_t(a)*nat + b] - first;
                    if (shift < 0 || shift >= count) continue;
                    for (const OrbitalRange& u : left[a])
                    {
                        for (const OrbitalRange& v : right[b])
                        {
                            for (int j = 0; j < v.count; ++j)
                            {
                                const size_t position = u.begin + size_t(v.begin + j) * rows;
                                const double* values = host.data() + size_t(shift) * pairs
                                                       + u.channel + size_t(v.channel+j)*channels;
                                const Complex factor=twist[size_t(a)*nat+b];
                                for (int i = 0; i < u.count; ++i)
                                {
                                    const double im=shifted ? imag[values-host.data()+i] : 0.;
                                    const Complex value=factor*Complex(values[i],im);
                                    if (adjoint) sum+=std::real(std::conj((*adjoint)[position+i])*value);
                                    else mode_value(metric[position+i],value);
                                }
                            }
                        }
                    }
                }
                if (adjoint) result[size_t(3) * a + axis] += 2 * sum;
            }
        }
    }
    return result;
}

template<class T>
Row project_modes(const Geometry& g, const TranslationGrid& grid, const FourierModes& modes,
                  void* library, cublasHandle_t handle, const ProcessGrid& shape, int stride,
                  const std::vector<T>* adjoint, const GammaProjector& pack, std::vector<T>& metric)
{
    using Mode = void(*)(cublasHandle_t, int, int, int, const double*, const double*, double*, double*,
                         double*, double*, size_t, bool);
    Mode project = reinterpret_cast<Mode>(dlsym(library, "fourier_mode"));
    if (!project) throw std::runtime_error(dlerror());
    const int channels = modes.channels;
    const size_t pairs = size_t(channels) * channels;
    const size_t pitch = checked_product(2 * modes.modes.size(), pairs);
    const int chunk = 2048;
    Buffer chi;
    Buffer quadrature;
    Buffer derivative;
    Buffer coefficients;
    Buffer orbitals;
    Buffer waves;
    chi.reserve(size_t(2) * channels * chunk);
    quadrature.reserve(size_t(2) * channels * chunk);
    if (adjoint) derivative.reserve(size_t(2) * channels * chunk);
    orbitals.load(modes.orbitals);
    const size_t entries = checked_product(adjoint ? 3 : 1, pitch);
    coefficients.reserve(entries);
    Row packet;
    const double start = grid_seconds();
    using Strain = void(*)(cublasHandle_t,int,int,int,const double*,const double*,double*,double*,
                           double*,const double*,double*);
    Strain contract = nullptr;
    Buffer panel;
    Buffer stress;
    if (adjoint && pack.strain)
    {
        contract = reinterpret_cast<Strain>(dlsym(library,"gamma_mode_strain"));
        if (!contract) throw std::runtime_error(dlerror());
        const Row zero(9);
        stress.load(zero);
        assemble_modes(g,grid,modes,handle,coefficients,shape,adjoint,true,panel,metric);
    }
    for (size_t q = 0; q < modes.modes.size(); ++q)
    {
        const std::vector<size_t>& indices = modes.waves[q];
        if (indices.empty()) throw std::invalid_argument("unoccupied Fourier mode");
        // Preserve this mode's real/imaginary strain pair in the existing
        // four-shift panel before the force projection overwrites axis 0.
        double* mode = coefficients.data + 2 * q * pairs;
        if (contract)
        {
            const size_t bytes = 2 * pairs * sizeof(double);
            check(cudaMemcpy(panel.data,mode,bytes,cudaMemcpyDeviceToDevice),"strain mode");
        }
        for (size_t first = 0; first < indices.size(); first += chunk)
        {
            const int count = std::min<size_t>(chunk, indices.size() - first);
            packet.resize(size_t(count) * stride);
            #pragma omp parallel for
            for (int i = 0; i < count; ++i) pack(packet.data() + size_t(i) * stride, indices[first + i]);
            waves.load(packet);
            const bool initial = first == 0;
            project(handle, channels, count, stride, waves.data, orbitals.data, chi.data, quadrature.data,
                    derivative.data, mode, pitch, initial);
            if (contract)
                contract(handle,channels,count,stride,waves.data,orbitals.data,chi.data,quadrature.data,
                         derivative.data,panel.data,stress.data);
        }
    }
    check(cudaDeviceSynchronize(), "Fourier projection");
    const double projected = grid_seconds();
    Row result = assemble_modes(g,grid,modes,handle,coefficients,shape,adjoint,false,panel,metric);
    if (contract)
    {
        const size_t nf = result.size();
        result.resize(nf+9);
        download(result.data()+nf,stress.data,9);
    }
    std::printf("FOURIER_MODES,%d,%d,%d,%d,%d,%d,%zu,%.9g,%.9g\n",
                shape.rank, int(adjoint != nullptr), grid.nx, grid.ny, grid.nz, channels, modes.modes.size(),
                projected - start, grid_seconds() - projected);
    return result;
}
}
}
#endif
