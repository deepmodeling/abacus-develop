#include "diago_ddla.h"

#if defined(__DDLA) && defined(__MPI)
#include "source_base/module_device/device.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <ddla/ddla.h>
#include <ddla/ddla_vector.h>

#if defined(__CUDA)
#include <cuda_runtime_api.h>
#elif defined(__ROCM)
#include <hip/hip_runtime_api.h>
#endif

#include <algorithm>
#include <complex>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

namespace hsolver
{
namespace
{
// The handle outlives every backend buffer, including during stack unwinding.
class Handle
{
  public:
    ddla::DdlaHandle_t value = nullptr;

    ~Handle()
    {
        ddla::ddlaDestroy(value);
    }

    Handle() = default;
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
};

void check_gpu_sharing(const ddla::DdlaHandle_t& handle, const MPI_Comm comm)
{
    int devices = 0;
    ddla::DDLA_CHECK(ddla::ddlaGetDeviceCount(handle, &devices));
    const int local_rank = base_device::information::get_node_rank_with_mpi_shared(MPI_COMM_WORLD);
    double invalid = local_rank >= devices ? 1.0 : 0.0;
    Parallel_Common::reduce_data(&invalid, 1, comm);
    if (invalid != 0.0)
    {
        throw std::runtime_error("GPU DDLA requires one MPI rank per visible GPU on each node");
    }
}

void check_gpu_binding(const MPI_Comm comm)
{
    const int bound = base_device::DeviceContext::instance().get_device_id();
    int current = -1;
#if defined(__CUDA)
    if (cudaGetDevice(&current) != cudaSuccess)
    {
        throw std::runtime_error("cannot query the current CUDA device");
    }
#elif defined(__ROCM)
    if (hipGetDevice(&current) != hipSuccess)
    {
        throw std::runtime_error("cannot query the current HIP device");
    }
#endif
    double invalid = bound >= 0 && bound != current ? 1.0 : 0.0;
    Parallel_Common::reduce_data(&invalid, 1, comm);
    if (invalid != 0.0)
    {
        throw std::runtime_error("LibDDLA changed the GPU selected by ABACUS");
    }
}
} // namespace

template <typename T>
void DiagoDdla<T>::diag(ModuleBase::MatrixBlock<T>& h,
                        ModuleBase::MatrixBlock<T>& s,
                        psi::Psi<T>& vectors,
                        double* eigenvalues)
{
    ModuleBase::timer::start("DiagoDdla", "diag");
    int info = 0;
    try
    {
        if (order_ <= 0 || bands_ <= 0 || bands_ > order_ || h.desc == nullptr || s.desc == nullptr)
        {
            throw std::invalid_argument("invalid DDLA problem dimensions or missing BLACS descriptors");
        }
        const int* desc = h.desc;
        const int* desc_end = desc + 9;
        if (!std::equal(desc, desc_end, s.desc) || desc[1] < 0 || desc[4] <= 0 || desc[2] != order_ || desc[3] != order_
            || desc[4] != desc[5] || desc[6] != 0 || desc[7] != 0)
        {
            throw std::invalid_argument("DDLA requires matching square, source-zero block-cyclic H/S layouts");
        }
        // Borrow the caller's BLACS grid, including its communicator. No grid
        // or backend state escapes this numerical solve.
        Parallel_Blkcyclic layout;
        layout.bind_descriptor(order_, order_, desc[4], desc[1]);
        const MPI_Comm comm = layout.comm();
        const int rows = layout.nrloc();
        const int cols = layout.ncloc();
        if (h.row != rows || h.col != cols || s.row != rows || s.col != cols || desc[8] < std::max(1, rows))
        {
            throw std::invalid_argument("DDLA matrix blocks do not match their descriptors");
        }
        const ddla::DdlaBackend backend = use_gpu_ ? ddla::DdlaBackend::GPU : ddla::DdlaBackend::CPU;
        if (!ddla::ddlaBackendAvailable(backend))
        {
            throw std::runtime_error("the linked LibDDLA installation does not support the selected CPU/GPU backend");
        }
        if (use_gpu_)
        {
#if !defined(__CUDA) && !defined(__ROCM)
            throw std::runtime_error("GPU DDLA requires a CUDA/ROCm-enabled ABACUS build");
#endif
            const int grid_size = Parallel_Common::comm_size(comm);
            const int world_size = Parallel_Common::comm_size(MPI_COMM_WORLD);
            if (grid_size != world_size)
            {
                throw std::runtime_error("GPU DDLA currently requires the full MPI process grid and kpar=1");
            }
        }
        Handle handle;
        ddla::DDLA_CHECK(ddla::ddlaInit(handle.value, backend));
        // kpar=1 keeps every rank in the same solve. The GPU guard must run
        // before creating CCL communicators, which cannot share a GPU.
        if (use_gpu_)
        {
            check_gpu_sharing(handle.value, comm);
        }
        const int process_rows = layout.nrproc();
        const int process_cols = layout.ncproc();
        ddla::DDLA_CHECK(ddla::ddlaSet(handle.value, comm, process_rows, process_cols, 'R'));
        if (use_gpu_)
        {
            check_gpu_binding(comm);
        }

        const std::size_t leading = desc[8];
        const std::size_t storage = leading * std::max(1, cols);
        const std::size_t pitch = leading * sizeof(T);
        const std::size_t width = static_cast<std::size_t>(rows) * sizeof(T);
        ddla::vector<T> h_work(handle.value, storage);
        ddla::vector<T> s_work(handle.value, storage);
        if (rows > 0 && cols > 0)
        {
            ddla::DDLA_CHECK(ddla::ddlaMemcpy2D(handle.value, h_work.data(), pitch, h.p, pitch, width, cols));
            ddla::DDLA_CHECK(ddla::ddlaMemcpy2D(handle.value, s_work.data(), pitch, s.p, pitch, width, cols));
        }
        std::vector<double> values(order_);
        ddla::phegvd(handle.value, 'V', 'U', order_, bands_, h_work.data(), desc,
                     s_work.data(), desc, values.data(), h_work.data(), desc, info);
        if (info == 0)
        {
            Parallel_Blkcyclic output;
            output.bind_descriptor(order_, bands_, desc[4], desc[1]);
            const int output_cols = output.ncloc();
            if (rows > 0 && output_cols > 0)
            {
                ddla::DDLA_CHECK(ddla::ddlaMemcpy2D(handle.value, vectors.get_pointer(), width,
                                                    h_work.data(), pitch, width, output_cols));
            }
            // The host density workflow may consume Psi immediately.
            ddla::DDLA_CHECK(ddla::ddlaSynchronize(handle.value));
            const double* values_begin = values.data();
            const double* values_end = values_begin + bands_;
            std::copy(values_begin, values_end, eigenvalues);
        }
    }
    catch (const std::exception& error)
    {
        const std::string message = std::string("LibDDLA generalized eigensolve failed: ") + error.what();
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    if (info != 0)
    {
        std::string message = "LibDDLA phegvd returned info=" + std::to_string(info);
        if (info > order_)
        {
            message += "; overlap matrix is not positive definite";
        }
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    ModuleBase::timer::end("DiagoDdla", "diag");
}

template class DiagoDdla<double>;
template class DiagoDdla<std::complex<double>>;
} // namespace hsolver
#endif
