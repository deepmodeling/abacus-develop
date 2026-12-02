#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H

#include "source_base/module_external/la/la_backend.h"

#include <cstddef>
#include <algorithm>
#include <stdexcept>
#include <utility>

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
    //! Borrow backend storage without freeing it. The owner must outlive this
    //! buffer. Backend lifetime/rebinding guards apply to borrowed buffers too.
    LaBuffer(const LaBackend* backend, void* storage, std::size_t bytes);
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
    //! Wait for queued operations, including on an empty local block.
    void synchronize() const;

  private:
    void free_storage() noexcept;

    const LaBackend* backend_ = nullptr;
    void* data_ = nullptr;
    std::size_t bytes_ = 0;
    bool owned_ = true;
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

//! Host-facing adapter for distributed operations. CPU input/output blocks are
//! borrowed; GPU blocks upload once and require explicit readback. This keeps
//! staging policy independent of ScaLAPACK, DDLA and the vendor GPU libraries.
template <typename T>
class LaHostMatrix
{
  public:
    explicit LaHostMatrix(const LaDesc& desc) : desc_(desc), buffer_(desc.backend, 0)
    {
        initialize(nullptr, nullptr, false, true, true, false);
    }
    LaHostMatrix(const LaDesc& desc, const T* input) : desc_(desc), buffer_(desc.backend, 0)
    {
        initialize(input, nullptr, true, false, false, false);
    }
    LaHostMatrix(const LaDesc& desc, T* output, bool copy_in) : desc_(desc), buffer_(desc.backend, 0)
    {
        initialize(output, output, copy_in, false, true, false);
    }
    //! Borrow a block already in backend memory, with no upload or allocation.
    static LaHostMatrix from_backend(const LaDesc& desc, T* storage)
    {
        LaHostMatrix result(desc, storage, BackendStorage{});
        return result;
    }
    const LaDesc& desc() const { return desc_; }
    const T* data() const { return static_cast<const T*>(buffer_.data()); }
    T* data()
    {
        if (!writable_) { throw std::logic_error("Cannot write a read-only LaHostMatrix"); }
        return static_cast<T*>(buffer_.data());
    }
    void refresh(const T* input)
    {
        if (count_ == 0) { return; }
        if (input == nullptr) { throw std::invalid_argument("Null matrix refresh input"); }
        if (!desc_.on_device() && !writable_)
        {
            buffer_ = LaBuffer(desc_.backend, const_cast<T*>(input), count_ * sizeof(T));
        }
        else { buffer_.upload(input, count_ * sizeof(T)); }
    }
    void copy_to_host(T* output) const
    {
        if (count_ > 0 && output == nullptr) { throw std::invalid_argument("Null matrix readback output"); }
        if (output != buffer_.data()) { buffer_.download(output, count_ * sizeof(T)); }
        buffer_.synchronize();
    }

  private:
    struct BackendStorage {};
    LaHostMatrix(const LaDesc& desc, T* storage, BackendStorage) : desc_(desc), buffer_(desc.backend, 0)
    {
        initialize(storage, storage, false, false, true, true);
    }
    void initialize(const T* input, T* output, bool copy_in, bool own, bool writable, bool backend_view)
    {
        if (desc_.backend != nullptr && desc_.backend->is_bound() && desc_.backend->ictxt() != desc_.ictxt())
        { throw std::invalid_argument("Matrix and backend must share one BLACS grid"); }
        count_ = desc_.local_size();
        writable_ = writable;
        const bool padding = output != nullptr && desc_.local_rows() < desc_.lld();
        const bool read_input = copy_in || padding;
        if (count_ > 0 && !own && ((read_input && input == nullptr) || (writable && output == nullptr)))
        { throw std::invalid_argument("Null storage for a nonempty LaHostMatrix"); }
        if ((count_ == 0 && (!backend_view || input == nullptr)) || own || (desc_.on_device() && !backend_view))
        {
            const std::size_t capacity = std::max<std::size_t>(count_, 1);
            buffer_ = LaBuffer(desc_.backend, capacity * sizeof(T));
            if (read_input && !backend_view && count_ > 0) { buffer_.upload(input, count_ * sizeof(T)); }
        }
        else
        {
            buffer_ = LaBuffer(desc_.backend, const_cast<T*>(input), count_ * sizeof(T));
        }
    }
    LaDesc desc_;
    LaBuffer buffer_;
    std::size_t count_ = 0;
    bool writable_ = false;
};
#endif

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_MATRIX_H
