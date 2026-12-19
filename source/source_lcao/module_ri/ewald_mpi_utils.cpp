#include "ewald_mpi_utils.h"

#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace EwaldVqDetail
{
int comm_rank()
{
#ifdef __MPI
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
#else
    return 0;
#endif
}

int comm_size()
{
#ifdef __MPI
    int size = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    return size;
#else
    return 1;
#endif
}

void reduce_min_over_ranks(int& value)
{
    Parallel_Reduce::reduce_min(value);
}

TailStats reduce_tail_stats(const TailStats& local)
{
    TailStats global = local;
    long long production_blocks = static_cast<long long>(local.production_blocks);
    long long shell_blocks = static_cast<long long>(local.shell_blocks);
    Parallel_Reduce::reduce_all(production_blocks);
    Parallel_Reduce::reduce_all(shell_blocks);
    global.production_blocks = static_cast<std::size_t>(production_blocks);
    global.shell_blocks = static_cast<std::size_t>(shell_blocks);

    Parallel_Reduce::reduce_max(global.reference_norm);
    Parallel_Reduce::reduce_all(global.sum_norm);
    Parallel_Reduce::reduce_max(global.hermitian_residual);
    Parallel_Reduce::reduce_max(global.max_norm);

    // The data of the worst block are known on the process that holds the
    // largest norm only. They are zero on the other processes and are added.
    const int rank = comm_rank();
    int holder = rank;
    if (local.max_norm != global.max_norm)
    {
        holder = std::numeric_limits<int>::max();
    }
    Parallel_Reduce::reduce_min(holder);
    int worst_key[5] = {0, 0, 0, 0, 0};
    double worst_values[3] = {0.0, 0.0, 0.0};
    if (rank == holder)
    {
        worst_key[0] = local.worst_key.atom_i;
        worst_key[1] = local.worst_key.atom_j;
        worst_key[2] = local.worst_key.cell[0];
        worst_key[3] = local.worst_key.cell[1];
        worst_key[4] = local.worst_key.cell[2];
        worst_values[0] = local.worst_bare_norm;
        worst_values[1] = local.worst_gaussian_norm;
        worst_values[2] = local.worst_distance;
    }
    Parallel_Reduce::reduce_all(worst_key, 5);
    Parallel_Reduce::reduce_all(worst_values, 3);
    global.worst_key = TailKey{worst_key[0], worst_key[1], {worst_key[2], worst_key[3], worst_key[4]}};
    global.worst_bare_norm = worst_values[0];
    global.worst_gaussian_norm = worst_values[1];
    global.worst_distance = worst_values[2];

    int coverage_complete = local.coverage_complete ? 1 : 0;
    Parallel_Reduce::reduce_min(coverage_complete);
    global.coverage_complete = coverage_complete != 0;
    return global;
}

std::vector<TailKey> distribute_tail_shell_keys(const std::vector<int>& atoms,
                                                const TailCell& production_period,
                                                const TailCell& probe_period,
                                                const int mpi_rank,
                                                const int mpi_size)
{
    if (mpi_rank < 0 || mpi_rank >= mpi_size)
    {
        throw std::invalid_argument("The rank is outside the range of processes");
    }
    const std::vector<TailCell> shell_cells = make_shell_cells(production_period, probe_period);
    std::vector<TailKey> local_shell;
    const std::size_t global_key_count = atoms.size() * atoms.size() * shell_cells.size();
    local_shell.reserve(global_key_count / static_cast<std::size_t>(mpi_size) + 1);
    for (const int atom_i : atoms)
    {
        for (const int atom_j : atoms)
        {
            for (const TailCell& cell : shell_cells)
            {
                const TailKey key{atom_i, atom_j, cell};
                if (shell_owner(key, mpi_size) == mpi_rank)
                {
                    local_shell.push_back(key);
                }
            }
        }
    }
    return local_shell;
}
} // namespace EwaldVqDetail
