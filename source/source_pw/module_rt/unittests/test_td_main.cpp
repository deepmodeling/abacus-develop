#include "source_base/parallel_global.h"
#include "source_pw/module_rt/unittests/td_test_utils.h"

#include <gtest/gtest.h>

// Bind the process-wide test parameters at the runner boundary.
td_test::Observables::Observables() : parameters_(PARAM) {}

int main(int argc, char **argv)
{
    int nproc = 1;
    int nthread = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, rank);
#ifdef __MPI
    POOL_WORLD = MPI_COMM_SELF;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
