#ifndef ABACUS_PPCG_INTERNAL_H
#define ABACUS_PPCG_INTERNAL_H

#include "diago_ppcg.h"
#include "hs_operator.h"
#include "kernels/ppcg_kernel_op.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include <ATen/kernels/lapack.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace hsolver
{
namespace
{

#ifdef _OPENMP
// Shared scheduling cutoff; an enumerator has no mutable or allocated storage.
enum
{
    openmp_work_threshold = 4096
};
#endif

// A whole-function timer also closes correctly on early return or exception.
class PPCGFunctionTimer
{
  public:
    explicit PPCGFunctionTimer(const char *function) : function_(function)
    {
        ModuleBase::timer::start("DiagoPPCG", function_);
    }

    ~PPCGFunctionTimer() { ModuleBase::timer::end("DiagoPPCG", function_); }

  private:
    const char *function_;
};

} // namespace
} // namespace hsolver

namespace hsolver
{
namespace
{

template <typename Value>
void reduce_pool_values(Value &value)
{
    Parallel_Reduce::reduce_pool(value);
}

template <typename Value>
void reduce_pool_values(Value *value, const int n)
{
    Parallel_Reduce::reduce_pool(value, n);
}

inline bool all_pool_operations_succeeded(const bool local_success)
{
    int failure_count = local_success ? 0 : 1;
    reduce_pool_values(&failure_count, 1);
    return failure_count == 0;
}

template <typename T, typename Device, typename Real>
Real max_generalized_residual(
    const T *hpsi,
    const T *spsi,
    const Real *eigenvalue,
    int ld,
    int n_dim,
    int ncol)
{
    const PPCGFunctionTimer timer("max_generalized_residual");
    typename PPCGWorkspaceType<T, Device>::type residual(ld * ncol, T(0));
    typename PPCGWorkspaceType<Real, Device>::type values(ncol, Real(0));
    base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(
        values.data(), eigenvalue, ncol);
    PPCGVectorOps<T, Device>::residual(n_dim, ld, ncol, hpsi, spsi, values.data(), residual.data());
    std::vector<double> nrm2_all(ncol, 0.0);
    PPCGVectorOps<T, Device>::column_products(n_dim, ld, ncol, residual.data(), residual.data(), nrm2_all.data());
    reduce_pool_values(nrm2_all.data(), ncol);
    Real max_res = 0;
    for (int j = 0; j < ncol; ++j)
    {
        const Real residual_norm = std::sqrt(Real(nrm2_all[j]));
        if (!std::isfinite(residual_norm))
        {
            return std::numeric_limits<Real>::infinity();
        }
        max_res = std::max(max_res, residual_norm);
    }
    return max_res;
}

template <typename T, typename Device>
void copy_values(const T *source, const int count, T *destination)
{
    if (count > 0)
    {
        base_device::memory::synchronize_memory_op<T, Device, Device>()(destination, source, count);
    }
}

template <typename T, typename Device>
void zero_values(T *destination, const int count)
{
    if (count > 0)
    {
        base_device::memory::set_memory_op<T, Device>()(destination, 0, count);
    }
}

template <typename T, typename Device, typename Buffer>
void set_zero(Buffer &values)
{
    zero_values<T, Device>(values.data(), int(values.size()));
}

template <typename T, typename Device>
typename PPCGWorkspaceType<T, Device>::type upload_values(const T *values, const int count)
{
    typename PPCGWorkspaceType<T, Device>::type result(count, T(0));
    if (count > 0)
    {
        base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>()(result.data(), values, count);
    }
    return result;
}

} // anonymous namespace
} // namespace hsolver

namespace hsolver
{
namespace
{

template <typename Scalar>
struct HermitianLapack
{
    using Real = typename container::GetTypeReal<Scalar>::type;
    using Device = container::DEVICE_CPU;

    static void sygvd(
        int n,
        Scalar *a,
        Scalar *b,
        Real *w)
    {
        std::vector<Scalar> eigenvectors(n * n);
        container::kernels::lapack_hegvd<Scalar, Device>()(n, n, a, b, w, eigenvectors.data());
        std::copy(eigenvectors.begin(), eigenvectors.end(), a);
    }
};

} // anonymous namespace
} // namespace hsolver

namespace hsolver
{
namespace
{

inline bool ppcg_contiguous_cols(const std::vector<int> &cols, int &first)
{
    if (cols.empty())
    {
        return false;
    }

    first = cols.front();
    for (int j = 0; j < int(cols.size()); ++j)
    {
        if (cols[j] != first + j)
        {
            return false;
        }
    }
    return true;
}

} // anonymous namespace

} // namespace hsolver

namespace hsolver
{
namespace
{
template <typename Real>
void open_residual_trace(
    std::ofstream &residual_trace,
    std::streamoff &trace_id,
    int ncol,
    std::ostream &log)
{
    const char *residual_trace_path = std::getenv("ABACUS_PPCG_RESIDUAL_TRACE");
    bool trace_writer = false;
    if (residual_trace_path != nullptr)
    {
        const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
        trace_writer = world.rank() == 0;
    }
    if (trace_writer)
    {
        // A single writer avoids file corruption when several MPI pools solve
        // different k-points concurrently.
        residual_trace.open(residual_trace_path, std::ios::out | std::ios::app | std::ios::ate);
        if (residual_trace.is_open())
        {
            trace_id = residual_trace.tellp();
        }
        if (residual_trace)
        {
#ifdef _WIN32
            char *full_path = ::_fullpath(nullptr, residual_trace_path, 0);
#else
            char *full_path = ::realpath(residual_trace_path, nullptr);
#endif
            if (full_path != nullptr)
            {
                const std::string trace_filename(full_path);
                std::free(full_path);
                log << "PPCG residual trace written: " << trace_filename << std::endl;
            }
            else
            {
                log << "WARNING: PPCG residual trace opened, but the full path could not be resolved: "
                    << residual_trace_path << std::endl;
            }
            residual_trace << std::setprecision(std::numeric_limits<Real>::max_digits10);
            // Preserve earlier k-points and SCF/ionic steps. The append offset
            // identifies this solve without a global counter or persistent state.
            if (trace_id == 0)
            {
                residual_trace << "iteration,stage,max_residual";
                for (int ib = 0; ib < ncol; ++ib)
                {
                    residual_trace << ",eigenvalue_" << ib;
                }
                residual_trace << ",local_overlap_min,local_overlap_max,local_overlap_condition"
                               << ",scf_iteration,kpoint,solve_id\n";
            }
        }
    }
}
} // namespace
} // namespace hsolver

#endif
