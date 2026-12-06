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

#endif
