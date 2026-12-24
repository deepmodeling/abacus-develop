#ifndef RIRS_TRANSLATION_DATA_H
#define RIRS_TRANSLATION_DATA_H

#include <vector>
#include <cstdio>
#include <algorithm>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <cuda_runtime.h>
#include "potential_data.h"
#include "matrix_extent.h"

namespace rirs
{
inline size_t sampling_sum(std::initializer_list<size_t> counts)
{
    size_t total=0;
    for (size_t count:counts)
    {
        if (count>std::numeric_limits<size_t>::max()-total)
            throw std::overflow_error("RI-RS sampling workspace overflow");
        total+=count;
    }
    return total;
}

inline int sampling_capacity(size_t budget,size_t fixed,size_t per_point,int maximum)
{
    if (maximum<=0 || !per_point) throw std::invalid_argument("RI-RS invalid tile extent");
    if (budget<fixed || budget-fixed<per_point) throw std::bad_alloc();
    const int points=std::min<size_t>(maximum,(budget-fixed)/per_point);
    return points>=64 ? (points/64)*64 : points;
}

// Query after the caller's matrices and this pass's inputs are resident.
// A retained reciprocal adjoint is already absent from the free count.
inline int sampling_tile_points(size_t fixed,size_t per_point,int maximum)
{
    size_t free_bytes=0;
    size_t total_bytes=0;
    if(cudaMemGetInfo(&free_bytes,&total_bytes)!=cudaSuccess)
        throw std::runtime_error("sampling memory query");
    const size_t margin=std::min(total_bytes/16,size_t(512)<<20);
    const size_t budget=free_bytes>margin ? (free_bytes-margin)/sizeof(double) : 0;
    const int tile=sampling_capacity(budget,fixed,per_point,maximum);
    std::printf("POINT_MEMORY,%d,%zu,%zu,%zu,%zu,%d\n", maximum, free_bytes, fixed, per_point, margin, tile);
    return tile;
}

struct SiteSamples
{
    int atom=-1;
    std::vector<double> center;
    std::vector<double> weights;
};

struct Sublattice
{
    int type=0;
    std::vector<double> origin;
    std::vector<SiteSamples> sites;
    std::vector<int> kept;
};

struct TranslationBasis
{
    int channels=0;
    std::vector<int> first;
    std::vector<int> image_atoms;
    std::vector<double> index;
    std::vector<double> defects;
    std::vector<double> defect_images;
    std::vector<std::vector<double>> images;
};

struct TranslationGrid
{
    int cells=0;
    int self_conjugate=0;
    int nx=0;
    int ny=0;
    int nz=0;
    double lx=0;
    double ly=0;
    double lz=0;
    std::vector<double> transform;
    std::vector<double> inverse;
    TranslationBasis ao;
    TranslationBasis aux;
    std::vector<std::vector<double>> offsets;
    std::vector<Sublattice> sublattices;
    std::vector<int> family;
    std::vector<int> cell;
    std::vector<int> residues;
    const PotentialData* potential=nullptr;
};

// The descriptor tile is reused for each basis. Its two image adjoints
// coexist until the end of the current family, before folding the moments.
struct ImageWorkspace
{
    size_t descriptors = 0;
    size_t gradients = 0;

    ImageWorkspace(const TranslationGrid& grid, bool strain)
    {
        descriptors = std::max(grid.ao.defect_images.size(), grid.aux.defect_images.size());
        for (size_t k = 0; k < grid.sublattices.size(); ++k)
        {
            const size_t ao = grid.ao.images[k].size();
            const size_t aux = grid.aux.images[k].size();
            descriptors = std::max({descriptors, ao, aux});
            if (strain) gradients = std::max(gradients, 3 * (ao / 7 + aux / 7));
        }
    }
};
}
#endif
