#ifndef ABACUS_RIRS_MATRIX_COLLECTIVE_H
#define ABACUS_RIRS_MATRIX_COLLECTIVE_H

#include "matrix_extent.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"

namespace rirs
{
// Parallel_Common represents complex doubles as pairs of MPI doubles.
template<class T>
void sum_matrix(T* values, std::size_t count, MPI_Comm comm)
{
    static_assert(sizeof(T) == sizeof(double) || sizeof(T) == 2 * sizeof(double), "RI-RS double precision");
    constexpr int components = sizeof(T) / sizeof(double);
    matrix_chunks(count, components, [&](std::size_t first, int length) {
        Parallel_Common::reduce_data(values + first, length, comm);
    });
}

// Sum the disjoint Fourier blocks on the BLACS world grid.
inline void sum_blocks(double* values, std::size_t count)
{
    matrix_chunks(count, 1, [&](std::size_t first, int length) {
        Parallel_Reduce::reduce_all(values + first, length);
    });
}

// Broadcast the stored exchange operator in MPI-sized pieces.
inline void broadcast_matrix(double* values, std::size_t count, MPI_Comm comm)
{
    matrix_chunks(count, 1, [&](std::size_t first, int length) {
        Parallel_Common::bcast_data(values + first, length, comm);
    });
}
} // namespace rirs
#endif
