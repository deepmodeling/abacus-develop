#ifndef ABACUS_RIRS_ORBITAL_GRADIENT_H
#define ABACUS_RIRS_ORBITAL_GRADIENT_H

#include "gpu.h"
#include "orbital_tables.h"
#include "quadrature_library.h"
#include "translation_data.h"
#include <dlfcn.h>

namespace rirs
{
template<class Samples, class Cell, class Basis>
void sampling_gradient_cpu(const Samples& k, const Cell& cell, const Geometry& g, const Basis& basis,
                           double cutoff, Row& bars, Row& forces)
{
    const int alpha = k.points.size() / g.ao.back();
    const int n = k.points.size();
    const int local=k.rows.size();
    std::vector<int> positions(n,-1);
    for (int i=0;i<local;++i)
    {
        const int row=k.rows[i];
        positions[row]=i;
    }
    for (int a = 0; a < cell.nat; ++a)
    {
        const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        for (size_t j = 0; j < g.images.size(); ++j)
        {
            const int b = g.images[j].first;
            Point grad;
            for (int i = alpha*g.ao[a]; i < alpha*g.ao[a+1]; ++i)
            {
                if (positions[i]<0) continue;
                const Point delta = k.points[i] - g.centers[j];
                if (delta.norm() < cutoff)
                {
                    double* bar = bars.data() + positions[i] + size_t(local)*g.ao[b];
                    evaluate(basis[g.type[b]],delta,bar,local,&grad);
                }
            }
            const Point separation = g.centers[j] - center;
            add_image_force(forces,cell.nat,a,b,separation,grad);
        }
    }
}

template<class Samples, class Cell, class Basis>
void sampling_gradient(const Samples& k, const Cell& cell, const Geometry& g, const Basis& basis,
                       double cutoff, Row& bars, Row& forces)
{
    const int local = k.rows.size();
    if (!local) return;
    QuadratureLibrary library;
    const char* path = std::getenv("RIRS_LIB");
    library.open(path);
    using Response = void (*)(int, int, int, const double*, const double*, const double*, const double*, double*);
    Response response = reinterpret_cast<Response>(dlsym(library.lib.get(), "point_response"));
    if (!response)
    {
        sampling_gradient_cpu(k, cell, g, basis, cutoff, bars, forces);
        return;
    }

    const int m = g.ao.back();
    const int alpha = k.points.size() / m;
    const int strain = forces.size() > size_t(3) * cell.nat ? 3 * cell.nat : 0;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    Row tables;
    const Basis* aux = nullptr;
    const GridPlan& plan = grid_plan();
    orbital_tables(basis, aux, g, plan, tables, offsets, counts);
    Row images;
    for (size_t j = 0; j < g.images.size(); ++j)
    {
        const int atom = g.images[j].first;
        const int type = g.type[atom];
        const Point& r = g.centers[j];
        const double lmax = basis[type].size() - 1;
        const double reach = std::min(cutoff, g.ao_radius[type]);
        images.insert(images.end(), {r.x, r.y, r.z, double(offsets[atom]), double(counts[atom]),
                                    lmax, reach, double(atom)});
    }

    const int count = g.images.size();
    const size_t fixed = sampling_sum({tables.size(), images.size(), forces.size()});
    const size_t per_row = size_t(m) + 7;
    const int cap = std::min(local, 2048);
    const int tile = sampling_tile_points(fixed, per_row, cap);
    Buffer radial;
    Buffer centers;
    Buffer points;
    Buffer adjoint;
    Buffer result;
    radial.load(tables);
    centers.load(images);
    adjoint.reserve(size_t(tile) * m);
    Row partial(forces.size());
    result.load(partial);
    Row xyz;
    for (int first = 0; first < local; first += tile)
    {
        const int rows = std::min(tile, local - first);
        xyz.clear();
        for (int i = 0; i < rows; ++i)
        {
            const int id = k.rows[first + i];
            const int column = id / alpha;
            const int a = std::upper_bound(g.ao.begin(), g.ao.end(), column) - g.ao.begin() - 1;
            const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
            const Point& q = k.points[id];
            xyz.insert(xyz.end(), {q.x, q.y, q.z, double(a), center.x, center.y, center.z});
        }
        points.load(xyz);
        const double* start = bars.data() + first;
        const size_t width = size_t(rows) * sizeof(double);
        const size_t pitch = size_t(local) * sizeof(double);
        if (cudaMemcpy2D(adjoint.data, width, start, pitch, width, m, cudaMemcpyHostToDevice) != cudaSuccess)
            throw std::runtime_error("RI-RS point adjoint upload");
        response(rows, count, strain, points.data, centers.data, radial.data, adjoint.data, result.data);
    }
    const size_t bytes = partial.size() * sizeof(double);
    if (cudaMemcpy(partial.data(), result.data, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
        throw std::runtime_error("RI-RS point gradient");
    for (size_t i = 0; i < forces.size(); ++i) forces[i] += partial[i];
}
}
#endif
