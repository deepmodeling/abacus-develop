#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H

#include "source_base/module_external/la/la_backend.h"

#include <cstddef>

namespace ModuleBase
{

//! Zero-initialized bytes in the memory of a backend: host memory for the
//! native and ddla_cpu kinds, device memory for ddla_gpu and gpu. A null
//! backend means host memory. While the buffer exists, its backend cannot be
//! released or rebound (see LaBackend).
class LaBuffer
{
  public:
    LaBuffer(const LaBackend* backend, std::size_t bytes);
    ~LaBuffer();
    LaBuffer(LaBuffer&& other) noexcept;
    LaBuffer& operator=(LaBuffer&& other) noexcept;
    LaBuffer(const LaBuffer&) = delete;
    LaBuffer& operator=(const LaBuffer&) = delete;

    void* data()
    {
        return data_;
    }
    const void* data() const
    {
        return data_;
    }
    std::size_t bytes() const
    {
        return bytes_;
    }
    LaKind kind() const
    {
        return backend_ != nullptr ? backend_->kind() : LaKind::native;
    }

    //! Copy bytes from host memory into the start of the buffer.
    void upload(const void* host, std::size_t bytes);
    //! Copy the start of the buffer to host memory; returns when the copy is done.
    void download(void* host, std::size_t bytes) const;
    //! Set every byte to zero.
    void zero();

  private:
    void free_storage() noexcept;

    const LaBackend* backend_ = nullptr;
    void* data_ = nullptr;
    std::size_t bytes_ = 0;
};

//! Elements of type T in the memory of a backend, e.g. LU pivots (int) or a
//! diagonal. Zero-initialized.
template <typename T>
class LaVector
{
  public:
    LaVector(const LaBackend* backend, const std::size_t count)
        : buffer_(backend, (count > 0 ? count : 1) * sizeof(T)), size_(count)
    {
    }

    T* data()
    {
        return static_cast<T*>(buffer_.data());
    }
    const T* data() const
    {
        return static_cast<const T*>(buffer_.data());
    }
    std::size_t size() const
    {
        return size_;
    }
    void upload(const T* host)
    {
        buffer_.upload(host, size_ * sizeof(T));
    }
    void download(T* host) const
    {
        buffer_.download(host, size_ * sizeof(T));
    }

  private:
    LaBuffer buffer_;
    std::size_t size_;
};

#ifdef __MPI
//! The local block of a distributed matrix in the memory of its backend
//! (desc.backend), lld * local columns elements, zero-initialized. A process
//! without local elements still gets one element, so data() is never null.
template <typename T>
class LaMatrix
{
  public:
    explicit LaMatrix(const LaDesc& desc)
        : desc_(desc), buffer_(desc.backend, (desc.local_size() > 0 ? desc.local_size() : 1) * sizeof(T)),
          size_(desc.local_size())
    {
    }

    //! Allocate and copy the local block (local_size() elements) from host.
    LaMatrix(const LaDesc& desc, const T* host) : LaMatrix(desc)
    {
        upload(host);
    }

    const LaDesc& desc() const
    {
        return desc_;
    }
    T* data()
    {
        return static_cast<T*>(buffer_.data());
    }
    const T* data() const
    {
        return static_cast<const T*>(buffer_.data());
    }
    //! Elements of the local block, padding rows included.
    std::size_t size() const
    {
        return size_;
    }
    //! Replace the local block with size() elements from host.
    void upload(const T* host)
    {
        buffer_.upload(host, size_ * sizeof(T));
    }
    //! Copy the local block to size() elements of host memory.
    void download(T* host) const
    {
        buffer_.download(host, size_ * sizeof(T));
    }

  private:
    LaDesc desc_;
    LaBuffer buffer_;
    std::size_t size_;
};
#endif

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H
