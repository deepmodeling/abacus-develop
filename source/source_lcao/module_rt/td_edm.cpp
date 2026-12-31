#include "td_edm.h"

#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#include "source_base/module_device/memory_op.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <algorithm>
#include <array>
#include <string>
#include <vector>

namespace module_rt
{

namespace
{
using Complex = std::complex<double>;
using Block = ModuleBase::MatrixBlock<Complex>;
} // namespace

// Only the BLACS root owns dense tensors. Reuse one host buffer for each
// redistribution and reuse the Hamiltonian storage for S after the GEMM.
struct EdmSolver::TensorWorkspace
{
    const Parallel_Blkcyclic& layout;
    int n;
    std::size_t size;
    bool root = true;
    ct::Tensor matrix;
    ct::Tensor density;
    ct::Tensor rhs;
    ct::Tensor pivots;
#ifdef __MPI
    std::array<int, 9> dense_desc;
    std::vector<Complex> staging;
    Complex empty = {};
#endif

    TensorWorkspace(const Parallel_Blkcyclic& layout_in, ct::DeviceType device) : layout(layout_in)
    {
        n = layout.nrglb();
        size = static_cast<std::size_t>(n) * n;
#ifdef __MPI
        if (layout.nrproc() * layout.ncproc() > 1)
        {
            root = layout.blacs_in_this_processor(0, 0);
            const std::size_t length = root ? size : 1;
            staging.resize(length);
            dense_desc = {{1, layout.ictxt(), n, n, n, n, 0, 0, n}};
        }
#endif
        if (!root)
        {
            return;
        }
#ifdef __CUDA
        if (device == ct::DeviceType::GpuDevice)
        {
            // Propagation can release the shared handles. Ensure they exist
            // once per force evaluation and leave teardown to the driver.
            ct::kernels::createGpuSolverHandle();
            ct::kernels::createGpuBlasHandle();
        }
#endif
        const ct::TensorShape shape({n, n});
        const ct::TensorShape pivot_shape({n});
        matrix = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
        density = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
        rhs = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
        pivots = ct::Tensor(ct::DataType::DT_INT, device, pivot_shape);
    }

    template <typename Device>
    void load(const Block& block, ct::Tensor& target)
    {
        const Complex* source = block.p;
#ifdef __MPI
        if (!staging.empty())
        {
            std::array<int, 9> desc;
            std::copy_n(block.desc, 9, desc.begin());
            Complex* local = layout.size() ? block.p : &empty;
            Cpxgemr2d(n, n, local, 1, 1, desc.data(), staging.data(), 1, 1, dense_desc.data(), layout.ictxt());
            source = staging.data();
        }
#endif
        if (root)
        {
            base_device::memory::synchronize_memory_op<Complex, Device, base_device::DEVICE_CPU> copy;
            copy(target.data<Complex>(), source, size);
        }
    }

    template <typename Device>
    void solve(const Block& hk, const Block& sk, Complex* dmk, Complex* output)
    {
        using KernelDevice = typename ct::PsiToContainer<Device>::type;
        load<Device>(hk, matrix);
#ifdef __MPI
        const int* desc = layout.desc();
#else
        const int* desc = nullptr;
#endif
        const Block dm{dmk, hk.row, hk.col, desc};
        load<Device>(dm, density);
        if (root)
        {
            const Complex one = 1.0;
            const Complex zero = 0.0;
            ct::kernels::blas_gemm<Complex, KernelDevice>()('N', 'N', n, n, n, &one, matrix.data<Complex>(), n,
                                                            density.data<Complex>(), n, &zero, rhs.data<Complex>(), n);
        }
        load<Device>(sk, matrix);
        if (root)
        {
            Complex* s = matrix.data<Complex>();
            Complex* x = rhs.data<Complex>();
            int* ipiv = pivots.data<int>();
            ct::kernels::lapack_getrf<Complex, KernelDevice>()(n, n, s, n, ipiv);
            ct::kernels::lapack_getrs<Complex, KernelDevice>()('N', n, n, s, n, ipiv, x, n);
            Complex* dest = output;
#ifdef __MPI
            if (!staging.empty())
            {
                dest = staging.data();
            }
#endif
            base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_CPU, Device> copy;
            copy(dest, x, size);
        }
#ifdef __MPI
        if (!staging.empty())
        {
            std::array<int, 9> local_desc;
            std::copy_n(desc, 9, local_desc.begin());
            Complex* local = layout.size() ? output : &empty;
            Cpxgemr2d(n, n, staging.data(), 1, 1, dense_desc.data(), local, 1, 1, local_desc.data(), layout.ictxt());
        }
#endif
    }
};

EdmSolver::EdmSolver(const Parallel_Blkcyclic& layout, EdmBackend backend) : layout_(layout), backend_(backend)
{
    x_.create(layout.ncloc(), layout.nrloc(), false);
    switch (backend_)
    {
#ifdef __MPI
    case EdmBackend::Distributed:
    {
        // Empty ranks still participate in the ScaLAPACK collectives.
        const std::size_t length = layout.size() ? layout.size() : std::max({1, layout.nrloc(), layout.ncloc()});
        overlap_.resize(length);
        if (!layout.size())
        {
            padding_.resize(3 * length);
        }
        pivots_.resize(layout.nrloc() + layout.nb());
        break;
    }
#endif
    case EdmBackend::TensorCPU:
        dense_.reset(new TensorWorkspace(layout, ct::DeviceType::CpuDevice));
        break;
#ifdef __CUDA
    case EdmBackend::TensorGPU:
        dense_.reset(new TensorWorkspace(layout, ct::DeviceType::GpuDevice));
        break;
#endif
    default:
        ModuleBase::WARNING_QUIT("EdmSolver", "Requested EDM backend is unavailable.");
    }
}

EdmSolver::~EdmSolver() = default;

const ModuleBase::ComplexMatrix& EdmSolver::cal_edm_k(const Block& hk, const Block& sk, Complex* dmk)
{
    ModuleBase::TITLE("EdmSolver", "cal_edm_k");
    ModuleBase::timer::start("TD_Efficiency", "cal_edm_k");
#ifdef __MPI
    if (backend_ == EdmBackend::Distributed)
    {
        const int n = layout_.nrglb();
        const int* desc = layout_.desc();
        const std::size_t size = layout_.size();
        const std::size_t length = overlap_.size();
        const Complex* h = size ? hk.p : padding_.data();
        const Complex* density = size ? dmk : padding_.data() + length;
        Complex* rhs = size ? x_.c : padding_.data() + 2 * length;
        if (size)
        {
            std::copy_n(sk.p, size, overlap_.data());
        }
        ScalapackConnector::gemm('N', 'N', n, n, n, 1.0, h, 1, 1, desc, density, 1, 1, desc, 0.0, rhs, 1, 1, desc);
        int info = 0;
        ScalapackConnector::gesv(n, n, overlap_.data(), 1, 1, desc, pivots_.data(), rhs, 1, 1, desc, &info);
        if (info != 0)
        {
            const std::string message = "Overlap solve failed, PZGESV info=" + std::to_string(info);
            ModuleBase::WARNING_QUIT("EdmSolver::cal_edm_k", message);
        }
    }
    else
#endif
#ifdef __CUDA
    if (backend_ == EdmBackend::TensorGPU)
    {
        dense_->solve<base_device::DEVICE_GPU>(hk, sk, dmk, x_.c);
    }
    else
#endif
    {
        dense_->solve<base_device::DEVICE_CPU>(hk, sk, dmk, x_.c);
    }
    ModuleBase::timer::end("TD_Efficiency", "cal_edm_k");
    return x_;
}
} // namespace module_rt
