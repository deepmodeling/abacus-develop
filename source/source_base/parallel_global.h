//==========================================================
// AUTHOR : Fang Wei, Mohan Chen
// DATE : 2008
// LAST UPDATE : 2009-3-23 mohan add GATHER_MINIMUM_DOUBLE
//==========================================================
#ifndef PARALLEL_GLOBAL_H
#define PARALLEL_GLOBAL_H

#include "parallel_comm.h"

#ifdef __MPI
#include <mpi.h>
#endif

namespace Parallel_Global
{
extern int mpi_number;
extern int omp_number;
//---------------------------
// call at the very first.
//---------------------------

// changed from read_mpi_parameters in 2024-1018
void read_pal_param(int argc, char** argv, int& NPROC, int& NTHREAD_PER_PROC, int& MY_RANK);

/**-------------------------------------------
 * call to split the "diago world"
 * the unit of first proc of each grid group
 * us the diag world.
 * for example, if we have 64 processors,
 * and diago_proc = 4,
 * then we have 4 'grid world', which
 * have 16, 16, 16, 16 processors each,
 * and the head of each 'grid world'
 * leads to the 'diag world', diag
 * is only carried out using those 4 proc.
 */
void split_diag_world(const int& diag_np, const int& nproc, const int& my_rank, int& drank, int& dsize, int& dcolor);
void split_grid_world(const int diag_np, const int& nproc, const int& my_rank, int& grank, int& gsize);

/**
 * @brief An interface function to call "Parallel_Global::divide_pools()"
 *
 */
void init_pools(const int& NPROC,
                const int& MY_RANK,
                const int& BNDPAR,
                const int& KPAR,
                int& NPROC_IN_BNDGROUP,
                int& RANK_IN_BPGROUP,
                int& MY_BNDGROUP,
                int& NPROC_IN_POOL,
                int& RANK_IN_POOL,
                int& MY_POOL);

void divide_pools(const int& NPROC,
                  const int& MY_RANK,
                  const int& BNDPAR,
                  const int& KPAR,
                  int& NPROC_IN_BNDGROUP,
                  int& RANK_IN_BPGROUP,
                  int& MY_BNDGROUP,
                  int& NPROC_IN_POOL,
                  int& RANK_IN_POOL,
                  int& MY_POOL);

/**
 * @brief Divide MPI processes into groups
 * @param[in] procs Number of MPI processes
 * @param[in] num_groups Number of groups
 * @param[in] rank Rank of the process
 * @param[out] procs_in_group Number of processes in each group
 * @param[out] my_group Group number of the process
 * @param[out] rank_in_group Rank of the process in the group
 * @param[in] even If true, require the number of processes in each group is the same
 */
void divide_mpi_groups(const int& procs,
                       const int& num_groups,
                       const int& rank,
                       int& procs_in_group,
                       int& my_group,
                       int& rank_in_group,
                       const bool even = false);

#ifdef __MPI
//! Return whether the MPI world has been initialized and is still available.
inline bool mpi_active()
{
    int initialized = 0;
    int finalized = 0;
    MPI_Initialized(&initialized);
    MPI_Finalized(&finalized);
    return initialized && !finalized;
}

//! Release MPI communicators and resources.
void finalize_mpi();

/**
 * @brief Abort all MPI processes immediately for unrecoverable errors
 *
 * Use this instead of finalize_mpi when one rank hits a rank-local fatal
 * error (e.g. std::bad_alloc) while peers may be blocked inside a collective:
 * finalize_mpi runs collective cleanup (MPI_Comm_free) and would hang,
 * whereas abort_mpi terminates the whole job without further communication.
 *
 * @param error_code exit status reported to the MPI runtime environment
 */
inline void abort_mpi(const int error_code)
{
    MPI_Abort(MPI_COMM_WORLD, error_code);
}
#endif

} // namespace Parallel_Global

#endif // PARALLEL_GLOBAL_H
