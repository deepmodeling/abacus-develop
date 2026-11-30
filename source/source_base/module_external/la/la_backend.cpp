#include "source_base/module_external/la/la_backend.h"

#include "source_base/module_external/la/la_backend_impl.h"
#include "source_base/module_external/la/la_kinds.h"

#ifdef __MPI
#include "source_base/block_cyclic_distribution.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#endif

#ifdef __DDLA
#include <ddla/ddla_handle_t.h>
#endif

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace ModuleBase
{

const char* la_kind_name(const LaKind kind)
{
    switch (kind)
    {
    case LaKind::native:
        return "native";
    case LaKind::ddla_cpu:
        return "ddla_cpu";
    case LaKind::ddla_gpu:
        return "ddla_gpu";
    case LaKind::gpu:
        return "gpu";
    }
    return "unknown";
}

bool la_kind_built(const LaKind kind)
{
    switch (kind)
    {
    case LaKind::native:
#ifdef __MPI
        return true;
#else
        return false;
#endif
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#if defined(__MPI) && defined(__DDLA)
        return true;
#else
        return false;
#endif
    case LaKind::gpu:
#if defined(__MPI) && (defined(__CUDA) || defined(__ROCM))
        return true;
#else
        return false;
#endif
    }
    return false;
}

bool la_kind_on_device(const LaKind kind)
{
    return kind == LaKind::ddla_gpu || kind == LaKind::gpu;
}

LaBackend::LaBackend() : impl_(new Impl)
{
}

LaBackend::LaBackend(const DdlaContext* context) : LaBackend()
{
#ifdef __DDLA
    if (context != nullptr && context->is_bound())
    {
        impl_->borrowed_ddla = context;
        kind_ = context->on_gpu() ? LaKind::ddla_gpu : LaKind::ddla_cpu;
        ictxt_ = context->ictxt();
        bound_ = true;
    }
#else
    if (context != nullptr)
    {
        throw std::invalid_argument("LaBackend: borrowing DDLA requires ENABLE_DDLA");
    }
#endif
}

LaBackend::~LaBackend()
{
    if (buffers_ > 0)
    {
        // Their memory would be freed with destroyed handles later.
        std::fprintf(stderr, "LaBackend destroyed while %zu of its buffers exist\n", buffers_);
        std::abort();
    }
    release();
}

void LaBackend::check_no_buffers(const char* op) const
{
    if (buffers_ > 0)
    {
        throw std::logic_error(std::string("LaBackend::") + op + ": " + std::to_string(buffers_)
                               + " buffers (LaMatrix, LaVector) of this backend still exist");
    }
}

LaBackend::Impl& LaBackend::impl() const
{
    return *impl_;
}

#ifdef __MPI
void LaBackend::bind(const BlockCyclicDistribution& dist, const LaKind kind)
{
    const int ictxt = dist.ictxt();
    if (ictxt < 0)
    {
        throw std::invalid_argument("LaBackend::bind: the block-cyclic distribution has no BLACS grid");
    }
    if (!la_kind_built(kind))
    {
        throw std::invalid_argument(std::string("LaBackend::bind: ABACUS is built without the ") + la_kind_name(kind)
                                    + " linear-algebra backend");
    }
#ifdef __DDLA
    if (kind == LaKind::ddla_gpu && !ddla::ddlaBackendAvailable(ddla::DdlaBackend::GPU))
    {
        throw std::invalid_argument("LaBackend::bind: this LibDDLA is built without GPU support");
    }
    if (kind == LaKind::ddla_cpu && !ddla::ddlaBackendAvailable(ddla::DdlaBackend::CPU))
    {
        throw std::invalid_argument("LaBackend::bind: this LibDDLA is built without CPU support");
    }
#endif
    if (kind == LaKind::gpu && dist.nrproc() * dist.ncproc() != 1)
    {
        throw std::invalid_argument("LaBackend::bind: kind gpu runs on a single-process grid, this grid has "
                                    + std::to_string(dist.nrproc() * dist.ncproc()) + " processes");
    }
    if (bound_ && kind_ == kind && ictxt_ == ictxt)
    {
        return;
    }
    check_no_buffers("bind");
    release();
    switch (kind)
    {
    case LaKind::native:
        break;
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#ifdef __DDLA
        impl_->ddla.bind(dist, kind == LaKind::ddla_gpu);
#endif
        break;
    case LaKind::gpu:
#if defined(__CUDA)
        if (cublasCreate(&impl_->blas) != CUBLAS_STATUS_SUCCESS)
        {
            impl_->blas = nullptr;
            throw std::runtime_error("LaBackend::bind: cublasCreate failed");
        }
        if (cusolverDnCreate(&impl_->solver) != CUSOLVER_STATUS_SUCCESS)
        {
            impl_->solver = nullptr;
            cublasDestroy(impl_->blas);
            impl_->blas = nullptr;
            throw std::runtime_error("LaBackend::bind: cusolverDnCreate failed");
        }
#elif defined(__ROCM)
        if (hipblasCreate(&impl_->blas) != HIPBLAS_STATUS_SUCCESS)
        {
            impl_->blas = nullptr;
            throw std::runtime_error("LaBackend::bind: hipblasCreate failed");
        }
        if (hipsolverCreate(&impl_->solver) != HIPSOLVER_STATUS_SUCCESS)
        {
            impl_->solver = nullptr;
            hipblasDestroy(impl_->blas);
            impl_->blas = nullptr;
            throw std::runtime_error("LaBackend::bind: hipsolverCreate failed");
        }
#endif
        break;
    }
    kind_ = kind;
    ictxt_ = ictxt;
    bound_ = true;
}
#endif

void LaBackend::release()
{
    check_no_buffers("release");
    if (impl_->workspace != nullptr)
    {
        la_detail::synchronize(this, kind_);
        la_detail::deallocate(this, kind_, impl_->workspace);
        impl_->workspace = nullptr;
        impl_->workspace_bytes = 0;
    }
#ifdef __DDLA
    impl_->borrowed_ddla = nullptr;
    impl_->ddla.release();
#endif
#if defined(__CUDA) || defined(__ROCM)
    if (impl_->solver != nullptr)
    {
#if defined(__CUDA)
        cusolverDnDestroy(impl_->solver);
#else
        hipsolverDestroy(impl_->solver);
#endif
        impl_->solver = nullptr;
    }
    if (impl_->blas != nullptr)
    {
#if defined(__CUDA)
        cublasDestroy(impl_->blas);
#else
        hipblasDestroy(impl_->blas);
#endif
        impl_->blas = nullptr;
    }
#endif
    kind_ = LaKind::native;
    ictxt_ = -1;
    bound_ = false;
}

LaDesc::LaDesc(const int* descriptor, const LaBackend* la_backend) : backend(la_backend)
{
    std::copy(descriptor, descriptor + 9, desc);
}

#ifdef __MPI
int LaDesc::local_rows() const
{
    if (desc[1] < 0)
    {
        return 0;
    }
    int nprow = 0;
    int npcol = 0;
    int myrow = 0;
    int mycol = 0;
    Cblacs_gridinfo(desc[1], &nprow, &npcol, &myrow, &mycol);
    if (myrow < 0 || myrow >= nprow)
    {
        return 0;
    }
    return numroc_(&desc[2], &desc[4], &myrow, &desc[6], &nprow);
}

int LaDesc::local_cols() const
{
    if (desc[1] < 0)
    {
        return 0;
    }
    int nprow = 0;
    int npcol = 0;
    int myrow = 0;
    int mycol = 0;
    Cblacs_gridinfo(desc[1], &nprow, &npcol, &myrow, &mycol);
    if (mycol < 0 || mycol >= npcol)
    {
        return 0;
    }
    return numroc_(&desc[3], &desc[5], &mycol, &desc[7], &npcol);
}

std::size_t LaDesc::local_size() const
{
    const int rows = local_rows();
    const int cols = local_cols();
    if (rows <= 0 || cols <= 0)
    {
        return 0;
    }
    return static_cast<std::size_t>(desc[8]) * static_cast<std::size_t>(cols);
}

std::size_t LaDesc::pivot_count() const
{
    return static_cast<std::size_t>(std::max(local_rows(), 0)) + static_cast<std::size_t>(desc[4]);
}
#endif

} // namespace ModuleBase
