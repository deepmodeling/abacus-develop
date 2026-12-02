#include "source_base/module_external/la/la_matrix.h"

#include "source_base/module_external/la/la_backend_impl.h"
#include "source_base/module_external/la/la_kinds.h"

#ifdef __DDLA
#include <ddla/ddla.h>
#endif
#if defined(__CUDA) || defined(__ROCM)
#include "source_base/module_device/gpu_runtime.h"
#endif

#include <cstdlib>
#include <cstring>
#include <new>
#include <stdexcept>
#include <string>

namespace ModuleBase
{

namespace la_detail
{
namespace
{
#if defined(__CUDA) || defined(__ROCM)
void check_gpu(const gpuError_t status, const char* what)
{
    if (status != gpuSuccess)
    {
        throw std::runtime_error(std::string("LaConnector: ") + what + " failed: " + gpuGetErrorString(status));
    }
}
#endif

#ifdef __DDLA
const ddla::DdlaHandle_t& ddla_handle(const LaBackend* backend)
{
    return backend->impl().ddla_context().handle();
}
#endif

// Memory of a kind, zeroed when zero is set.
void* allocate_bytes(const LaBackend* backend, const LaKind kind, const std::size_t bytes, const bool zero)
{
    if (bytes == 0)
    {
        return nullptr;
    }
    void* data = nullptr;
    switch (kind)
    {
    case LaKind::native:
        data = zero ? std::calloc(bytes, 1) : std::malloc(bytes);
        if (data == nullptr)
        {
            throw std::bad_alloc();
        }
        return data;
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#ifdef __DDLA
        ddla::DDLA_CHECK(ddla::ddlaMalloc(ddla_handle(backend), &data, bytes));
        if (zero)
        {
            ddla::DDLA_CHECK(ddla::ddlaMemset(ddla_handle(backend), data, 0, bytes));
        }
        return data;
#else
        break;
#endif
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        check_gpu(gpuMalloc(&data, bytes), "gpuMalloc");
        if (zero)
        {
            check_gpu(gpuMemset(data, 0, bytes), "gpuMemset");
        }
        return data;
#else
        break;
#endif
    }
    (void)backend;
    throw unsupported("allocate", kind, "not built");
}
} // namespace

void* allocate(const LaBackend* backend, const LaKind kind, const std::size_t bytes)
{
    return allocate_bytes(backend, kind, bytes, true);
}

void deallocate(const LaBackend* backend, const LaKind kind, void* data) noexcept
{
    if (data == nullptr)
    {
        return;
    }
    switch (kind)
    {
    case LaKind::native:
        std::free(data);
        return;
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#ifdef __DDLA
        (void)ddla::ddlaFree(ddla_handle(backend), data);
#endif
        return;
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        (void)gpuFree(data);
#endif
        return;
    }
    (void)backend;
}

void copy_from_host(const LaBackend* backend, const LaKind kind, void* dst, const void* host, const std::size_t bytes)
{
    if (bytes == 0)
    {
        return;
    }
    switch (kind)
    {
    case LaKind::native:
        std::memcpy(dst, host, bytes);
        return;
    case LaKind::ddla_cpu:
#ifdef __DDLA
        // A host-to-host copy runs at once, not after work queued on the handle.
        ddla::DDLA_CHECK(ddla::ddlaSynchronize(ddla_handle(backend)));
        ddla::DDLA_CHECK(ddla::ddlaMemcpy(ddla_handle(backend), dst, host, bytes));
        return;
#else
        break;
#endif
    case LaKind::ddla_gpu:
#ifdef __DDLA
        // The copy is queued; the caller may reuse a pageable source right away.
        ddla::DDLA_CHECK(ddla::ddlaMemcpy(ddla_handle(backend), dst, host, bytes));
        ddla::DDLA_CHECK(ddla::ddlaSynchronize(ddla_handle(backend)));
        return;
#else
        break;
#endif
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        check_gpu(gpuMemcpy(dst, host, bytes, gpuMemcpyHostToDevice), "gpuMemcpy");
        return;
#else
        break;
#endif
    }
    (void)backend;
    throw unsupported("copy_from_host", kind, "not built");
}

void copy_to_host(const LaBackend* backend, const LaKind kind, void* host, const void* src, const std::size_t bytes)
{
    if (bytes == 0)
    {
        return;
    }
    switch (kind)
    {
    case LaKind::native:
        std::memcpy(host, src, bytes);
        return;
    case LaKind::ddla_cpu:
#ifdef __DDLA
        // A host-to-host copy runs at once, not after work queued on the handle.
        ddla::DDLA_CHECK(ddla::ddlaSynchronize(ddla_handle(backend)));
        ddla::DDLA_CHECK(ddla::ddlaMemcpy(ddla_handle(backend), host, src, bytes));
        return;
#else
        break;
#endif
    case LaKind::ddla_gpu:
#ifdef __DDLA
        // Queued after the work on the handle; wait for the copy to land.
        ddla::DDLA_CHECK(ddla::ddlaMemcpy(ddla_handle(backend), host, src, bytes));
        ddla::DDLA_CHECK(ddla::ddlaSynchronize(ddla_handle(backend)));
        return;
#else
        break;
#endif
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        check_gpu(gpuMemcpy(host, src, bytes, gpuMemcpyDeviceToHost), "gpuMemcpy");
        return;
#else
        break;
#endif
    }
    (void)backend;
    throw unsupported("copy_to_host", kind, "not built");
}

void fill_zero(const LaBackend* backend, const LaKind kind, void* data, const std::size_t bytes)
{
    if (bytes == 0)
    {
        return;
    }
    switch (kind)
    {
    case LaKind::native:
        std::memset(data, 0, bytes);
        return;
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#ifdef __DDLA
        ddla::DDLA_CHECK(ddla::ddlaMemset(ddla_handle(backend), data, 0, bytes));
        return;
#else
        break;
#endif
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        check_gpu(gpuMemset(data, 0, bytes), "gpuMemset");
        return;
#else
        break;
#endif
    }
    (void)backend;
    throw unsupported("zero", kind, "not built");
}

void synchronize(const LaBackend* backend, const LaKind kind)
{
    switch (kind)
    {
    case LaKind::native:
        return;
    case LaKind::ddla_cpu:
    case LaKind::ddla_gpu:
#ifdef __DDLA
        ddla::DDLA_CHECK(ddla::ddlaSynchronize(ddla_handle(backend)));
        return;
#else
        break;
#endif
    case LaKind::gpu:
#if defined(__CUDA) || defined(__ROCM)
        // The gpu kind works on the default stream.
        check_gpu(gpuStreamSynchronize(0), "gpuStreamSynchronize");
        return;
#else
        break;
#endif
    }
    (void)backend;
    throw unsupported("synchronize", kind, "not built");
}

void* workspace(const LaBackend* backend, const std::size_t bytes)
{
    LaBackend::Impl& impl = backend->impl();
    if (bytes > impl.workspace_bytes)
    {
        const LaKind kind = backend->kind();
        if (impl.workspace != nullptr)
        {
            // Queued operations may still use the old workspace.
            synchronize(backend, kind);
            deallocate(backend, kind, impl.workspace);
            impl.workspace = nullptr;
            impl.workspace_bytes = 0;
        }
        impl.workspace = allocate_bytes(backend, kind, bytes, false);
        impl.workspace_bytes = bytes;
    }
    return impl.workspace;
}
} // namespace la_detail

LaBuffer::LaBuffer(const LaBackend* backend, const std::size_t bytes)
    : backend_(backend), bytes_(bytes)
{
    data_ = la_detail::allocate(backend_, kind(), bytes);
    if (backend_ != nullptr)
    {
        ++backend_->buffers_;
    }
}

LaBuffer::LaBuffer(const LaBackend* backend, void* storage, const std::size_t bytes)
    : backend_(backend), data_(storage), bytes_(bytes), owned_(false)
{
    if (bytes > 0 && storage == nullptr) { throw std::invalid_argument("Null borrowed LaBuffer storage"); }
    if (backend_ != nullptr) { ++backend_->buffers_; }
}

LaBuffer::~LaBuffer()
{
    free_storage();
}

LaBuffer::LaBuffer(LaBuffer&& other) noexcept
    : backend_(other.backend_), data_(other.data_), bytes_(other.bytes_), owned_(other.owned_)
{
    other.backend_ = nullptr;
    other.data_ = nullptr;
    other.bytes_ = 0;
}

LaBuffer& LaBuffer::operator=(LaBuffer&& other) noexcept
{
    if (this != &other)
    {
        free_storage();
        backend_ = other.backend_;
        data_ = other.data_;
        bytes_ = other.bytes_;
        owned_ = other.owned_;
        other.backend_ = nullptr;
        other.data_ = nullptr;
        other.bytes_ = 0;
    }
    return *this;
}

void LaBuffer::free_storage() noexcept
{
    if (owned_) { la_detail::deallocate(backend_, kind(), data_); }
    if (backend_ != nullptr)
    {
        --backend_->buffers_;
        backend_ = nullptr;
    }
    data_ = nullptr;
    bytes_ = 0;
}

void LaBuffer::upload(const void* host, const std::size_t bytes)
{
    if (bytes > bytes_)
    {
        throw std::invalid_argument("LaBuffer::upload: more bytes than the buffer holds");
    }
    la_detail::copy_from_host(backend_, kind(), data_, host, bytes);
}

void LaBuffer::download(void* host, const std::size_t bytes) const
{
    if (bytes > bytes_)
    {
        throw std::invalid_argument("LaBuffer::download: more bytes than the buffer holds");
    }
    la_detail::copy_to_host(backend_, kind(), host, data_, bytes);
}

void LaBuffer::zero()
{
    la_detail::fill_zero(backend_, kind(), data_, bytes_);
}

} // namespace ModuleBase

namespace ModuleBase
{
void LaBuffer::synchronize() const
{
    la_detail::synchronize(backend_, kind());
}
}
