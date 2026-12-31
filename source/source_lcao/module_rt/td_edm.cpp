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
#include <cassert>
#include <string>
#include <vector>

namespace module_rt
{

namespace
{
using Complex = std::complex<double>;
using Block = ModuleBase::MatrixBlock<Complex>;

#ifdef __MPI
void distributed_edm(const Parallel_Blkcyclic& layout,
                     const Block& hk,
                     const Block& sk,
                     const Complex* dmk,
                     ModuleBase::ComplexMatrix& x)
{
    const int n = layout.nrglb();
    const int* desc = layout.desc();
    const std::size_t size = layout.size();
    // Empty ranks also participate in both collectives and need valid storage.
    const std::size_t length = size ? size : std::max({1, layout.nrloc(), layout.ncloc()});
    std::vector<Complex> s(length);
    std::vector<Complex> padding(size ? 0 : 3 * length);
    const Complex* h = size ? hk.p : padding.data();
    const Complex* density = size ? dmk : padding.data() + length;
    Complex* rhs = size ? x.c : padding.data() + 2 * length;
    if (size)
    {
        std::copy_n(sk.p, size, s.data());
    }
    // Solve S X = H P directly. Neither input is overwritten.
    ScalapackConnector::gemm('N', 'N', n, n, n, 1.0, h, 1, 1, desc, density, 1, 1, desc, 0.0, rhs, 1, 1, desc);
    std::vector<int> ipiv(layout.nrloc() + layout.nb());
    int info = 0;
    ScalapackConnector::gesv(n, n, s.data(), 1, 1, desc, ipiv.data(), rhs, 1, 1, desc, &info);
    if (info != 0)
    {
        ModuleBase::WARNING_QUIT("distributed_edm", "Overlap solve failed, PZGESV info=" + std::to_string(info));
    }
}
#endif

// Gather on the BLACS root for the tensor backend. Serial builds already own the dense matrices.
template <typename Device>
void tensor_edm(const Parallel_Blkcyclic& layout,
                const Block& h_mat,
                const Block& s_mat,
                Complex* dmk,
                ModuleBase::ComplexMatrix& edmk)
{
    const int nlocal = layout.nrglb();
    assert(nlocal >= 0);

    // ct_device_type = ct::DeviceType::CpuDevice or ct::DeviceType::GpuDevice
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    // ct_Device = ct::DEVICE_CPU or ct::DEVICE_GPU
    using ct_Device = typename ct::PsiToContainer<Device>::type;

    // Memory operations
    using syncmem_complex_h2d_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>;
    using syncmem_complex_d2h_op
        = base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, Device>;

#ifdef __CUDA
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        // Initialize cuBLAS & cuSOLVER handle
        ct::kernels::createGpuSolverHandle();
        ct::kernels::createGpuBlasHandle();
    }
#endif // __CUDA

    const std::size_t matrix_size = static_cast<std::size_t>(nlocal) * nlocal;
    Complex* edm_dest = edmk.c;
    const std::complex<double>* h_src = h_mat.p;
    const std::complex<double>* s_src = s_mat.p;
    const std::complex<double>* dmk_src = dmk;
#ifdef __MPI
    const int nprocs = layout.nrproc() * layout.ncproc();
    const bool is_root = layout.blacs_in_this_processor(0, 0);
    const int context = layout.ictxt();
    // A single block on BLACS (0, 0), matching the original gather/scatter layout.
    int dense_desc[9] = {1, context, nlocal, nlocal, nlocal, nlocal, 0, 0, nlocal};
    std::array<int, 9> local_desc;
    std::copy_n(layout.desc(), 9, local_desc.begin());

    std::vector<std::complex<double>> h_global;
    std::vector<std::complex<double>> s_global;
    std::vector<std::complex<double>> dmk_global;
    std::vector<std::complex<double>> edm_global;

    if (nprocs > 1)
    {
        // Non-root ranks only supply addressable buffers to the redistribution calls.
        const std::size_t dense_size = is_root ? matrix_size : 1;
        h_global.resize(dense_size);
        s_global.resize(dense_size);
        dmk_global.resize(dense_size);
        edm_global.resize(dense_size);
        std::array<int, 9> h_desc;
        std::array<int, 9> s_desc;
        std::copy_n(h_mat.desc, 9, h_desc.begin());
        std::copy_n(s_mat.desc, 9, s_desc.begin());
        Cpxgemr2d(nlocal, nlocal, h_mat.p, 1, 1, h_desc.data(), h_global.data(), 1, 1, dense_desc, context);
        Cpxgemr2d(nlocal, nlocal, s_mat.p, 1, 1, s_desc.data(), s_global.data(), 1, 1, dense_desc, context);
        Cpxgemr2d(nlocal, nlocal, dmk, 1, 1, local_desc.data(), dmk_global.data(), 1, 1, dense_desc, context);
        h_src = h_global.data();
        s_src = s_global.data();
        dmk_src = dmk_global.data();
        edm_dest = edm_global.data();
    }

#else
    const bool is_root = true;
#endif
    if (is_root)
    {
        ct::Tensor H_dev;
        ct::Tensor S_dev;
        ct::Tensor DMK_dev;
        ct::Tensor ipiv_dev;

        // Allocate and Copy (H2D)
        H_dev = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({nlocal, nlocal}));
        syncmem_complex_h2d_op()(H_dev.template data<std::complex<double>>(), h_src, matrix_size);

        S_dev = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({nlocal, nlocal}));
        syncmem_complex_h2d_op()(S_dev.template data<std::complex<double>>(), s_src, matrix_size);

        DMK_dev = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({nlocal, nlocal}));
        syncmem_complex_h2d_op()(DMK_dev.template data<std::complex<double>>(), dmk_src, matrix_size);

        ipiv_dev = ct::Tensor(ct::DataType::DT_INT, ct_device_type, ct::TensorShape({nlocal}));
        ipiv_dev.zero();

        const Complex one = 1.0;
        const Complex zero = 0.0;
        ct::Tensor rhs(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({nlocal, nlocal}));
        Complex* x = rhs.template data<Complex>();
        Complex* s = S_dev.template data<Complex>();
        int* pivots = ipiv_dev.template data<int>();
        ct::kernels::blas_gemm<Complex, ct_Device>()('N', 'N', nlocal, nlocal, nlocal,
                                                    &one, H_dev.template data<Complex>(), nlocal,
                                                    DMK_dev.template data<Complex>(), nlocal, &zero, x, nlocal);
        ct::kernels::lapack_getrf<Complex, ct_Device>()(nlocal, nlocal, s, nlocal, pivots);
        ct::kernels::lapack_getrs<Complex, ct_Device>()('N', nlocal, nlocal, s, nlocal, pivots, x, nlocal);
        syncmem_complex_d2h_op()(edm_dest, x, matrix_size);
    }

#ifdef __MPI
    if (nprocs > 1)
    {
        Cpxgemr2d(nlocal, nlocal, edm_global.data(), 1, 1, dense_desc, edmk.c, 1, 1, local_desc.data(), context);
    }
#endif

#ifdef __CUDA
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        // Destroy cuBLAS & cuSOLVER handle
        ct::kernels::destroyGpuSolverHandle();
        ct::kernels::destroyGpuBlasHandle();
    }
#endif // __CUDA
}
} // namespace

void cal_edm_k(const Parallel_Blkcyclic& layout,
               const Block& hk,
               const Block& sk,
               Complex* dmk,
               ModuleBase::ComplexMatrix& x,
               EdmBackend backend)
{
    ModuleBase::TITLE("module_rt", "cal_edm_k");
    ModuleBase::timer::start("TD_Efficiency", "cal_edm_k");
    x.create(layout.ncloc(), layout.nrloc());
    switch (backend)
    {
#ifdef __MPI
    case EdmBackend::Distributed:
        distributed_edm(layout, hk, sk, dmk, x);
        break;
#endif
    case EdmBackend::TensorCPU:
        tensor_edm<base_device::DEVICE_CPU>(layout, hk, sk, dmk, x);
        break;
#ifdef __CUDA
    case EdmBackend::TensorGPU:
        tensor_edm<base_device::DEVICE_GPU>(layout, hk, sk, dmk, x);
        break;
#endif
    default:
        ModuleBase::WARNING_QUIT("cal_edm_k", "Requested EDM backend is unavailable.");
    }
    ModuleBase::timer::end("TD_Efficiency", "cal_edm_k");
}

void hermitian_edm(const Parallel_Blkcyclic& layout, ModuleBase::ComplexMatrix& x)
{
#ifdef __MPI
    const int n = layout.nrglb();
    const int* desc = layout.desc();
    const std::size_t size = layout.size();
    const std::size_t length = size ? size : std::max({1, layout.nrloc(), layout.ncloc()});
    std::vector<Complex> source(length);
    std::vector<Complex> padding(size ? 0 : length);
    Complex* output = size ? x.c : padding.data();
    if (size)
    {
        std::copy_n(x.c, size, source.data());
    }
    ScalapackConnector::tranc(n, n, 0.5, source.data(), 1, 1, desc, 0.5, output, 1, 1, desc);
#else
    x = 0.5 * (x + ModuleBase::transpose(x, true));
#endif
}
} // namespace module_rt
