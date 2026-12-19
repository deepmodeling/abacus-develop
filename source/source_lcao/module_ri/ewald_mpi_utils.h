#ifndef EWALD_MPI_UTILS_H
#define EWALD_MPI_UTILS_H

// Collective operations of the check of the real-space range of the Ewald
// sums. They act on all processes of the program. The definitions are in
// ewald_mpi_utils.cpp.

#include "ewald_tail_utils.h"

#include <cstddef>
#include <vector>

namespace EwaldVqDetail
{
/// Rank of this process, starting from zero.
int comm_rank();

/// Number of processes.
int comm_size();

/// Replaces the value by its minimum over all processes.
void reduce_min_over_ranks(int& value);

/// Statistics of the tail on all processes: the counts and the sum are
/// added, the norms are maximal, and the data of the worst block come from
/// the process that holds it.
TailStats reduce_tail_stats(const TailStats& local);

/// The keys of the shell cells outside the production range that are
/// handled by one process.
std::vector<TailKey> distribute_tail_shell_keys(const std::vector<int>& atoms,
                                                const TailCell& production_period,
                                                const TailCell& probe_period,
                                                const int mpi_rank,
                                                const int mpi_size);
} // namespace EwaldVqDetail

#endif
