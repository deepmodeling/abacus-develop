#ifndef ABACUS_LR_DAVIDSON_H
#define ABACUS_LR_DAVIDSON_H

#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/hs_operator.h"

#include <vector>

namespace LR
{

struct DavidsonSolveSettings
{
    int roots;
    int local_dimension;
    int subspace_multiplier;
    double tolerance;
    int max_iterations;
    int projected_solver;
    int block_size;
};

/// Solve the LR eigenproblem with identity overlap and host input/output amplitudes.
/// The GPU path keeps the Davidson subspace on device and stages the host Hamiltonian action.
template <typename T>
int solve_dav_subspace(const hsolver::HSOperator<T>& host_operator,
                      T* amplitudes,
                      double* eigenvalues,
                      const std::vector<double>& precondition,
                      const DavidsonSolveSettings& settings,
                      const hsolver::diag_comm_info& comm,
                      bool use_gpu);

} // namespace LR
#endif
