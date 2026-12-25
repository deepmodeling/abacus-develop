#ifndef ABACUS_PARALLEL_SHARED_MEMORY_H
#define ABACUS_PARALLEL_SHARED_MEMORY_H

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>

#ifdef __MPI
#include <mpi.h>
#endif

namespace Parallel_Common
{

// Published, read-only storage. All local owners must release it in the same
// collective order before MPI finalization. Each node owns an independent copy.
class SharedDoubleBuffer
{
    friend class SharedMemoryContext;
  public:
    ~SharedDoubleBuffer();
    SharedDoubleBuffer(const SharedDoubleBuffer&) = delete;
    SharedDoubleBuffer& operator=(const SharedDoubleBuffer&) = delete;
    const double* data() const { return data_; }
    std::size_t size() const { return size_; }
    int node_rank() const { return node_rank_; }
    int node_size() const { return node_size_; }

  private:
    SharedDoubleBuffer() = default;
    void publish() const;
    double* data_ = nullptr;
    std::size_t size_ = 0;
    int node_rank_ = 0;
    int node_size_ = 1;
#ifdef __MPI
    MPI_Comm node_comm_ = MPI_COMM_NULL;
    MPI_Win window_ = MPI_WIN_NULL;
#endif
};

// A default context retains private storage. The caller supplies its own
// calculation communicator when all participants build identical table layouts.
class SharedMemoryContext
{
  public:
    SharedMemoryContext() = default;
#ifdef __MPI
    explicit SharedMemoryContext(const MPI_Comm parent) : parent_(parent) {}
#endif
    // Collective over the supplied communicator. The callback fills count
    // doubles on one rank per node; the returned buffer is already published.
    // The callback receives nullptr to use the caller's existing private storage
    // (serial, singleton, empty or incompatible layouts). Never retain the
    // writable pointer. A shared initializer failure aborts the communicator.
    std::shared_ptr<const SharedDoubleBuffer> build(
        const std::size_t count,
        const std::uint64_t layout,
        const std::function<void(double*)>& initialize) const;

    // Each node rank writes a disjoint range before publication. Private
    // fallback calls initialize(nullptr, 0, 1) on each participant.
    std::shared_ptr<const SharedDoubleBuffer> build_parallel(
        const std::size_t count,
        const std::uint64_t layout,
        const std::function<void(double*, int, int)>& initialize) const;

  private:
    std::shared_ptr<SharedDoubleBuffer> allocate(const std::size_t count,
                                                const std::uint64_t layout) const;
#ifdef __MPI
    MPI_Comm parent_ = MPI_COMM_NULL;
#endif
};

} // namespace Parallel_Common

#endif
