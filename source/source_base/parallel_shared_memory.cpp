#include "parallel_shared_memory.h"

#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <string>

namespace Parallel_Common
{

#ifdef __MPI
namespace
{
void check_shared_call(const int status, const char* operation, const MPI_Comm comm)
{
    if (status == MPI_SUCCESS)
    {
        return;
    }
    char message[MPI_MAX_ERROR_STRING];
    int length = 0;
    MPI_Error_string(status, message, &length);
    std::cerr << operation << " failed: " << std::string(message, length) << std::endl;
    MPI_Abort(comm, status);
    std::abort();
}
} // namespace
#endif

std::shared_ptr<const SharedDoubleBuffer> SharedMemoryContext::build(
    const std::size_t count,
    const std::uint64_t layout,
    const std::function<void(double*)>& initialize) const
{
    return build_parallel(count, layout, [&initialize](double* data, int rank, int)
    {
        if (rank == 0)
        {
            initialize(data);
        }
    });
}

std::shared_ptr<const SharedDoubleBuffer> SharedMemoryContext::build_parallel(
    const std::size_t count,
    const std::uint64_t layout,
    const std::function<void(double*, int, int)>& initialize) const
{
    const std::shared_ptr<SharedDoubleBuffer> storage = allocate(count, layout);
    if (!storage)
    {
        initialize(nullptr, 0, 1);
        return nullptr;
    }
    try
    {
        initialize(storage->data_, storage->node_rank(), storage->node_size());
    }
    catch (const std::exception& error)
    {
        std::cerr << "Shared buffer initializer failed: " << error.what() << std::endl;
#ifdef __MPI
        MPI_Abort(parent_, MPI_ERR_OTHER);
#endif
        std::abort();
    }
    catch (...)
    {
        std::cerr << "Shared buffer initializer failed with an unknown exception" << std::endl;
#ifdef __MPI
        MPI_Abort(parent_, MPI_ERR_OTHER);
#endif
        std::abort();
    }
    storage->publish();
    return storage;
}

std::shared_ptr<SharedDoubleBuffer> SharedMemoryContext::allocate(const std::size_t count,
                                                                const std::uint64_t layout) const
{
#ifdef __MPI
    if (parent_ == MPI_COMM_NULL)
    {
        return nullptr;
    }
    MPI_Comm node = MPI_COMM_NULL;
    int status = MPI_Comm_split_type(parent_, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    check_shared_call(status, "MPI_Comm_split_type", parent_);
    MPI_Comm_set_errhandler(node, MPI_ERRORS_RETURN);
    int rank = 0;
    int ranks = 0;
    MPI_Comm_rank(node, &rank);
    MPI_Comm_size(node, &ranks);
    const std::uint64_t description[2] = {static_cast<std::uint64_t>(count), layout};
    std::uint64_t minimum[2];
    std::uint64_t maximum[2];
    status = MPI_Allreduce(description, minimum, 2, MPI_UINT64_T, MPI_MIN, node);
    check_shared_call(status, "shared layout minimum", node);
    status = MPI_Allreduce(description, maximum, 2, MPI_UINT64_T, MPI_MAX, node);
    check_shared_call(status, "shared layout maximum", node);
    const bool compatible = minimum[0] == maximum[0] && minimum[1] == maximum[1];
    if (ranks == 1 || count == 0 || !compatible)
    {
        MPI_Comm_free(&node);
        return nullptr;
    }
    const std::size_t limit = static_cast<std::size_t>(std::numeric_limits<MPI_Aint>::max()) / sizeof(double);
    if (count > limit)
    {
        std::cerr << "Shared buffer size exceeds MPI_Aint: " << count << " doubles" << std::endl;
        MPI_Abort(node, MPI_ERR_COUNT);
        std::abort();
    }
    std::shared_ptr<SharedDoubleBuffer> buffer(new SharedDoubleBuffer());
    buffer->node_comm_ = node;
    buffer->node_rank_ = rank;
    buffer->node_size_ = ranks;
    buffer->size_ = count;
    const std::size_t bytes = count * sizeof(double);
    const MPI_Aint local_bytes = rank == 0 ? static_cast<MPI_Aint>(bytes) : 0;
    const int displacement = sizeof(double);
    void* local = nullptr;
    status = MPI_Win_allocate_shared(local_bytes, displacement, MPI_INFO_NULL, node, &local, &buffer->window_);
    check_shared_call(status, "MPI_Win_allocate_shared", node);
    MPI_Aint queried_bytes = 0;
    int queried_displacement = 0;
    void* shared = nullptr;
    status = MPI_Win_shared_query(buffer->window_, 0, &queried_bytes, &queried_displacement, &shared);
    check_shared_call(status, "MPI_Win_shared_query", node);
    if (queried_bytes != static_cast<MPI_Aint>(bytes) || queried_displacement != displacement || shared == nullptr)
    {
        std::cerr << "Invalid shared buffer mapping" << std::endl;
        MPI_Abort(node, MPI_ERR_OTHER);
        std::abort();
    }
    buffer->data_ = static_cast<double*>(shared);
    status = MPI_Win_lock_all(0, buffer->window_);
    check_shared_call(status, "MPI_Win_lock_all", node);
    return buffer;
#else
    (void)count;
    (void)layout;
    return nullptr;
#endif
}

void SharedDoubleBuffer::publish() const
{
#ifdef __MPI
    int status = MPI_Win_sync(window_);
    check_shared_call(status, "MPI_Win_sync before publication", node_comm_);
    status = MPI_Barrier(node_comm_);
    check_shared_call(status, "shared publication barrier", node_comm_);
    status = MPI_Win_sync(window_);
    check_shared_call(status, "MPI_Win_sync after publication", node_comm_);
#endif
}

SharedDoubleBuffer::~SharedDoubleBuffer()
{
#ifdef __MPI
    if (window_ != MPI_WIN_NULL)
    {
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (finalized)
        {
            std::cerr << "Shared window outlived MPI; release buffer owners before finalization" << std::endl;
            std::abort();
        }
        int status = MPI_Win_unlock_all(window_);
        check_shared_call(status, "MPI_Win_unlock_all", node_comm_);
        status = MPI_Win_free(&window_);
        check_shared_call(status, "MPI_Win_free", node_comm_);
    }
    if (node_comm_ != MPI_COMM_NULL)
    {
        MPI_Comm_free(&node_comm_);
    }
#endif
}

} // namespace Parallel_Common
