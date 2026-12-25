#ifndef ABACUS_RIRS_COULOMB_PROJECTION_H
#define ABACUS_RIRS_COULOMB_PROJECTION_H

#include "coulomb_metric.h"
#include "gpu.h"
#include "local_domains.h"
#include "distribution.h"
#include "sampling.h"
#include "translations.h"

#include <type_traits>
#include <vector>

namespace rirs
{
// Summing exp(i q.R) over BvK images selects G+q and cancels the 1/Nk
// of the supercell volume. A nonzero transfer uses the entire shifted
// sphere, including the partner of every wave at a Nyquist point.
template<class Basis>
void build_potential(PotentialData& field, const RangeSplit& split, const Geometry& g,
                     const Point& shift, bool complex_transfer, const ModuleBase::Matrix3& reference,
                     const Points& centers, const Basis& basis, GammaRadials& radial, bool strain)
{
    if (!split.gamma) return;
    const ModuleBase::Matrix3& lattice=g.lattice;
    const double volume=std::abs(lattice.Det());
    ReciprocalSphere sphere;
    sphere.reference=reference;
    sphere.radius = split.split_gmax ? split.split_gmax : 10 * split.gamma;
    const bool half=shift.norm2()==0.;
    const GammaWaves waves=sphere.enumerate(lattice,shift,half);
    if (waves.vectors.empty()) return;
    double maximum=0.;
    for (const Point& q:waves.vectors)
    {
        const double length=q.norm();
        maximum=std::max(maximum,length);
    }
    radial.build(basis,maximum);
    const GammaProjector pack(waves,radial,volume,split,strain,half,basis);
    field.stride=pack.stride();
    field.channels=dimension(pack.harmonics.size());
    const size_t count=waves.indices.size();
    const size_t length=checked_product(count,field.stride);
    field.waves.resize(length);
    field.residues.resize(3*count);
    #pragma omp parallel for
    for (size_t k=0;k<count;++k)
    {
        const double q2=waves.vectors[k].norm2();
        const CoulombWave v=split.complement(q2);
        const double weight=(half && k ? 2. : 1.)/volume;
        const double scale=weight*v.value;
        const double slope=2*weight*v.slope;
        double* packet=field.waves.data()+k*field.stride;
        pack.amplitudes(packet,k,scale,slope);
        for (int i=0;i<3;++i) field.residues[3*k+i]=waves.indices[k][i];
    }
    if (strain && half)
    {
        Row bare(field.stride);
        pack.amplitudes(bare.data(),0,1.,0.);
        for (int i=0;i<9;++i)
            for (int h=0;h<field.channels;++h)
                field.correction.push_back(bare[3+h]*split.zero.strain[i]/volume);
    }
    // The real kernel evaluates cos(Q.(r-B)-l*pi/2). Adding pi/2 to
    // the column angle evaluates its sine with the same analytic response.
    const int parts=complex_transfer ? 2 : 1;
    for (int part=0;part<parts;++part)
    {
        for (size_t a=0;a<centers.size();++a)
        {
            const Point& center=centers[a];
            for (int j=0;j<g.naux(a);++j)
            {
                const int h=pack.initial[g.type[a]]+j;
                const double angle=M_PI*(pack.harmonics[h].l+part)/2;
                field.columns.insert(field.columns.end(),{center.x,center.y,center.z,angle,double(h),double(a)});
            }
        }
    }
    const double radius=*std::max_element(g.aux_radius.begin(),g.aux_radius.end());
}

namespace distributed
{
// One span is contiguous both on this process and in a single atom's basis.
struct OrbitalRange
{
    int atom;
    int offset;
    int begin;
    int count;
};

template<class T>
struct MetricColumns
{
    std::vector<OrbitalRange> right;
    int rows;
    int cols;
    const std::vector<T>* adjoint;
    std::vector<T>* metric;
};

// A dense owner has one block. A local owner has one block per neighbor.
template<class T>
struct MetricRow
{
    std::vector<OrbitalRange> left;
    std::vector<MetricColumns<T>> blocks;
};

struct WavePackets
{
    Row host;
    Buffer device;

    int load(const GammaProjector& pack, const std::vector<size_t>* indices, size_t first, int chunk);
};

struct FourierDomain
{
    int rank;
    int ranks;
    const ProcessGrid* grid;

    void sum(Row& panel, size_t count) const;
};

template<class T>
Row project_modes(const Geometry& g, const Points& centers, const GammaProjector& pack,
                  const TranslationGrid& grid, const FourierDomain& domain, const Point& transfer,
                  const std::vector<MetricRow<T>>& tiles, bool differentiate);

template<class T>
Row transfer_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                    const ProcessGrid& shape, const std::vector<T>* adjoint, const Point& transfer,
                    std::vector<T>& metric, const FourierOptions& options);

template<class T>
Row transfer_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                    const ProcessGrid& shape, const std::vector<T>* adjoint, const Point& transfer,
                    std::vector<T>& metric)
{
    const FourierOptions options{};
    return transfer_blocks(g, centers, pack, shape, adjoint, transfer, metric, options);
}

template<class T>
Row project_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                   const ProcessGrid& shape, const std::vector<T>* adjoint, std::vector<T>& metric)
{
    FourierOptions options;
    options.direct = true;
    const Point origin;
    return transfer_blocks(g, centers, pack, shape, adjoint, origin, metric, options);
}

Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                   const ProcessGrid& shape, const Row* adjoint, const FourierOptions& options);

inline Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                          const ProcessGrid& shape, const Row* adjoint)
{
    const FourierOptions options{};
    return fourier_blocks(g, centers, pack, shape, adjoint, options);
}
} // namespace distributed

// Only the central image enters the reciprocal metric. Its position is
// shared by the direct projection and translation-family detection.
template<class CV, class Cell, class Project>
Row project_metric(CV& cv, const Cell& cell, RadialTable& table, const Point& shift,
                   bool half, bool strain, Project project)
{
    Geometry g(cell, cv);
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis = cv.raw_basis(false);
    const GammaWaves waves = table.sample(basis, g.lattice, shift, half);
    if (waves.vectors.empty()) throw std::invalid_argument("empty RI-RS reciprocal sphere");
    const GammaProjector pack(waves, table.radial, cell.omega, table.split, strain, half, basis);
    for (int a = 0; a < cell.nat; ++a)
    {
        g.images.push_back({a, {0, 0, 0}});
        const Point center = cell.lat0 * cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        g.centers.push_back(center);
    }
    return project(g, pack);
}

template<class CV, class Cell>
Row distributed_fourier(CV& cv, const Cell& cell, const distributed::ProcessGrid& shape,
                        const Row* adjoint, bool strain, RadialTable& table)
{
    const Point origin;
    return project_metric(cv, cell, table, origin, true, strain,
        [&](const Geometry& g, const GammaProjector& pack) {
            return distributed::fourier_blocks(g, g.centers, pack, shape, adjoint, table.projection);
        });
}

// A nonzero transfer samples the full shifted sphere, including at Nyquist.
template<class T, class CV, class Cell>
Row shifted_metric(CV& cv, const Cell& cell, const distributed::ProcessGrid& grid, const Point& transfer,
                   RadialTable& table, const std::vector<T>* adjoint, bool strain, std::vector<T>& metric)
{
    return project_metric(cv, cell, table, transfer, false, strain,
        [&](const Geometry& g, const GammaProjector& pack) {
            return distributed::transfer_blocks(g, g.centers, pack, grid, adjoint, transfer,
                                                metric, table.projection);
        });
}

template<class CV, class Cell>
Row shifted_metric(CV& cv, const Cell& cell, const distributed::ProcessGrid& grid, const Point& transfer,
                   RadialTable& table, const Row* adjoint, bool strain, Row& metric)
{
    if (transfer.norm2())
        return shifted_metric<double>(cv, cell, grid, transfer, table, adjoint, strain, metric);
    if (adjoint) return distributed_fourier(cv, cell, grid, adjoint, strain, table);
    metric = distributed_fourier(cv, cell, grid, nullptr, false, table);
    return Row();
}

namespace linear
{
// blocks[local_g][k] is column-major with h = layout.q_nbrs[g][k].
using SparseBlocks = std::vector<std::vector<Row>>;

Row sparse_blocks(const Geometry& g, const GammaProjector& pack, const LinearLayout& layout,
                  SparseBlocks* metric, const SparseBlocks* adjoint, const FourierOptions& options);

template<class CV, class Cell>
Row sparse_fourier(CV& cv, const Cell& cell, const LinearLayout& layout, SparseBlocks* metric,
                   const SparseBlocks* adjoint, bool strain, RadialTable& table)
{
    const Point origin;
    return project_metric(cv, cell, table, origin, true, strain,
        [&](const Geometry& g, const GammaProjector& pack) {
            return sparse_blocks(g, pack, layout, metric, adjoint, table.projection);
        });
}
} // namespace linear
} // namespace rirs
#endif
