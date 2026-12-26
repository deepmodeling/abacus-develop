#ifndef ABACUS_RIRS_ORBITAL_GRID_H
#define ABACUS_RIRS_ORBITAL_GRID_H

#include "distribution.h"
#include "sampling_points.h"
#include <algorithm>
#include <climits>
#include <cstddef>
#include <new>
#include <stdexcept>
#include <vector>

namespace rirs
{
// The host checks each species before CUDA evaluates any of its image records.
constexpr int max_orbital_l = 10;
constexpr int orbital_harmonics = (max_orbital_l + 1) * (max_orbital_l + 1);

struct RadialSample
{
    double value;
    double slope;
};

// The tabulated slopes and the returned derivative are with respect to radius.
#ifdef __CUDACC__
__host__ __device__
#endif
inline RadialSample hermite_radial(const double* p, double h, double t)
{
    // Load both value/slope pairs at the point of use. Passing them as
    // separate scalars changes CUDA FMA contraction for nearly singular fits.
    const double u = 1.0 - t;
    const double value = u * u * ((1.0 + 2.0 * t) * p[0] + h * t * p[1])
                         + t * t * ((3.0 - 2.0 * t) * p[2] + h * (t - 1.0) * p[3]);
    const double slope = 6.0 * t * u * (p[2] - p[0]) / h
                         + u * (1.0 - 3.0 * t) * p[1] + t * (3.0 * t - 2.0) * p[3];
    return {value, slope};
}
constexpr size_t direct_points = 4096;
inline size_t sample_row_capacity(int m, int p, size_t available)
{
    if (m < 0 || p < 0) throw std::invalid_argument("RI-RS negative basis size");
    // Allow for both directions and a packed copy of all AO columns.
    const size_t fixed = direct_points * (size_t(m) + p);
    const size_t per_row = size_t(3) * m + p + 2 * direct_points;
    const size_t margin = size_t(1) << 30;
    const size_t budget = available > margin ? (available - margin) / sizeof(double) : 0;
    return budget > fixed ? (budget - fixed) / per_row : 0;
}

// Fold a tall matrix onto the two 65535-wide axes of a CUDA launch.
// Compute dimensions on the host before converting them to a device grid.
struct SamplingShape
{
    unsigned int x;
    unsigned int y;
    unsigned int z;

    SamplingShape(size_t blocks, int count)
    {
        if (!blocks || blocks > INT_MAX || count <= 0)
            throw std::invalid_argument("RI-RS invalid sampling dimensions");
        x = static_cast<unsigned int>(blocks);
        y = std::min(count, 65535);
        z = 1 + (count - 1) / y;
    }
};
} // namespace rirs

#if defined(__CUDA) || defined(__CUDACC__)
#include <cuda_runtime.h>

inline dim3 sampling_grid(size_t blocks, int count)
{
    const rirs::SamplingShape shape(blocks, count);
    return dim3(shape.x, shape.y, shape.z);
}

inline void sampling_check(const char* kernel)
{
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error(kernel);
}

inline void sampling_clear(double* data, size_t count)
{
    const size_t bytes = rirs::checked_product(count, sizeof(double));
    if (bytes && cudaMemset(data, 0, bytes) != cudaSuccess)
        throw std::runtime_error("RI-RS sampling initialization");
}
#endif
#endif
