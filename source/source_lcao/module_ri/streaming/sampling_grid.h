#ifndef RIRS_SAMPLING_GRID_H
#define RIRS_SAMPLING_GRID_H

#include "matrix_extent.h"
#include <cuda_runtime.h>

// Flatten a tall launch into the two 65535-wide CUDA grid axes.
// Empty inputs are handled at the sampling boundary before launch.
inline dim3 sampling_grid(size_t blocks, int count)
{
    if (!blocks || blocks > INT_MAX || count <= 0)
        throw std::invalid_argument("RI-RS invalid sampling dimensions");
    const unsigned int y = std::min(count, 65535);
    const unsigned int z = 1 + (count - 1) / y;
    return dim3(blocks, y, z);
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
