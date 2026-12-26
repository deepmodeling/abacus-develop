#include "lr_davidson.h"

#include "source_hsolver/diago_dav_subspace.h"

#include <complex>
#include <iostream>
#include <stdexcept>

#if defined(__CUDA) || defined(__ROCM)
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#include "source_base/module_device/memory_op.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#endif

namespace LR
{
namespace
{
template <typename T, typename Device>
int diagonalize(const hsolver::HSOperator<T, Device>& op,
                T* amplitudes,
                double* eigenvalues,
                const std::vector<double>& precondition,
                const DavidsonSolveSettings& settings,
                const hsolver::diag_comm_info& comm)
{
    hsolver::Diago_DavSubspace<T, Device> solver(precondition,
                                               settings.roots,
                                               settings.local_dimension,
                                               settings.subspace_multiplier,
                                               settings.tolerance,
                                               settings.max_iterations,
                                               comm,
                                               settings.projected_solver,
                                               settings.block_size);
    const std::vector<double> thresholds(settings.roots, settings.tolerance);
    const bool scf = false;
    return solver.diag(op, amplitudes, settings.local_dimension, eigenvalues, thresholds, scf);
}

#if defined(__CUDA) || defined(__ROCM)
using CPU = base_device::DEVICE_CPU;
using GPU = base_device::DEVICE_GPU;

template <typename T>
class DeviceHamiltonian final : public hsolver::HSOperator<T, GPU>
{
  public:
    DeviceHamiltonian(const hsolver::HSOperator<T>& host_operator,
                      std::vector<T>& host_trial_amplitudes,
                      std::vector<T>& host_h_times_amplitudes)
        : host_operator_(host_operator),
          host_trial_amplitudes_(host_trial_amplitudes),
          host_h_times_amplitudes_(host_h_times_amplitudes)
    {
    }

    // LR's Hamiltonian acts on the complete excitation space, including all k points.
    void update_k(int) override {}

    void hpsi(const T* x, T* hx, const int ld, const int columns) const override
    {
        const std::size_t count = static_cast<std::size_t>(ld) * columns;
        if (count > host_trial_amplitudes_.size() || count > host_h_times_amplitudes_.size())
        {
            throw std::invalid_argument("LR Davidson Hamiltonian block exceeds its staging workspace");
        }
        T* const trial_amplitudes = host_trial_amplitudes_.data();
        T* const h_times_amplitudes = host_h_times_amplitudes_.data();
        if (count > 0)
        {
            base_device::memory::synchronize_memory_op<T, CPU, GPU>()(trial_amplitudes, x, count);
        }
        host_operator_.hpsi(trial_amplitudes, h_times_amplitudes, ld, columns);
        if (count > 0)
        {
            base_device::memory::synchronize_memory_op<T, GPU, CPU>()(hx, h_times_amplitudes, count);
        }
    }

    void spsi(const T* x, T* sx, const int ld, const int columns) const override
    {
        const std::size_t count = static_cast<std::size_t>(ld) * columns;
        if (count > 0)
        {
            base_device::memory::synchronize_memory_op<T, GPU, GPU>()(sx, x, count);
        }
    }

  private:
    const hsolver::HSOperator<T>& host_operator_;
    std::vector<T>& host_trial_amplitudes_;
    std::vector<T>& host_h_times_amplitudes_;
};

template <typename T>
int diagonalize_on_device(const hsolver::HSOperator<T>& host_operator,
                          T* amplitudes,
                          double* eigenvalues,
                          const std::vector<double>& precondition,
                          const DavidsonSolveSettings& settings,
                          const hsolver::diag_comm_info& comm)
{
    ModuleBase::createGpuBlasHandle();
    ct::kernels::createGpuBlasHandle();
    ct::kernels::createGpuSolverHandle();

    const std::int64_t count = static_cast<std::int64_t>(settings.local_dimension) * settings.roots;
    const std::int64_t capacity = std::max<std::int64_t>(count, 1);
    const ct::DataType type = ct::DataTypeToEnum<T>::value;
    ct::Tensor device_amplitudes(type, ct::DeviceType::GpuDevice, {capacity});
    T* const vectors = device_amplitudes.data<T>();
    if (count > 0)
    {
        base_device::memory::synchronize_memory_op<T, GPU, CPU>()(vectors, amplitudes, count);
    }

    // One solve reuses the host blocks X and H X for at most settings.roots trial vectors at a time.
    std::vector<T> host_trial_amplitudes(capacity);
    std::vector<T> host_h_times_amplitudes(capacity);
    const DeviceHamiltonian<T> device_operator(host_operator, host_trial_amplitudes, host_h_times_amplitudes);
    const int iterations = diagonalize(device_operator, vectors, eigenvalues, precondition, settings, comm);
    if (count > 0)
    {
        base_device::memory::synchronize_memory_op<T, CPU, GPU>()(amplitudes, vectors, count);
    }
    return iterations;
}
#endif
} // namespace

template <typename T>
int solve_dav_subspace(const hsolver::HSOperator<T>& host_operator,
                      T* amplitudes,
                      double* eigenvalues,
                      const std::vector<double>& precondition,
                      const DavidsonSolveSettings& settings,
                      const hsolver::diag_comm_info& comm,
                      const bool use_gpu)
{
    if (comm.rank == 0)
    {
        const char* backend = use_gpu ? "GPU" : "CPU";
        std::cout << "LR Davidson backend=" << backend << '\n';
    }
    if (use_gpu)
    {
#if defined(__CUDA) || defined(__ROCM)
        return diagonalize_on_device(host_operator, amplitudes, eigenvalues, precondition, settings, comm);
#else
        throw std::runtime_error("GPU LR Davidson requires a GPU-enabled build");
#endif
    }
    return diagonalize(host_operator, amplitudes, eigenvalues, precondition, settings, comm);
}

template int solve_dav_subspace<double>(const hsolver::HSOperator<double>&,
                                      double*,
                                      double*,
                                      const std::vector<double>&,
                                      const DavidsonSolveSettings&,
                                      const hsolver::diag_comm_info&,
                                      bool);
template int solve_dav_subspace<std::complex<double>>(const hsolver::HSOperator<std::complex<double>>&,
                                                    std::complex<double>*,
                                                    double*,
                                                    const std::vector<double>&,
                                                    const DavidsonSolveSettings&,
                                                    const hsolver::diag_comm_info&,
                                                    bool);

} // namespace LR
