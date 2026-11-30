#ifndef ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_H
#define ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_H

#include <cstddef>
#include <memory>

#ifdef __MPI
#include <mpi.h>
#endif

class BlockCyclicDistribution;

namespace ModuleBase
{

class DdlaContext;

//! The library that runs LaConnector operations on one BLACS grid, and where
//! their matrices live.
enum class LaKind
{
    //! ScaLAPACK on host memory; needs no binding.
    native,
    //! LibDDLA with a CPU handle, host memory.
    ddla_cpu,
    //! LibDDLA with a GPU handle (CUDA or HIP), device memory.
    ddla_gpu,
    //! The GPU vendor libraries on a single-process (1 x 1) grid, device
    //! memory: cuBLAS / cuSOLVER with CUDA, hipBLAS / hipSOLVER with ROCm.
    gpu
};

//! Name of a kind for messages ("native", "ddla_cpu", ...).
const char* la_kind_name(LaKind kind);

//! Whether this build can bind a backend of the kind. A kind can still fail
//! to bind at run time, e.g. ddla_gpu with a LibDDLA built without GPUs.
bool la_kind_built(LaKind kind);

//! Whether matrices of the kind live in device memory.
bool la_kind_on_device(LaKind kind);

//! The library handles of one kind on one BLACS grid. They are created once
//! by bind() and kept until release() or destruction, so every operation on
//! the grid reuses them. An unbound backend runs as LaKind::native.
//!
//! Owned by the code that owns the grid (the ESolver for the LCAO grids). It
//! must outlive every LaDesc and LaMatrix that refers to it: while a LaBuffer
//! (LaMatrix, LaVector) of the backend exists, the backend cannot be released
//! or bound to another grid or kind, and destroying it stops the program.
class LaBackend
{
  public:
    LaBackend();
    //! Borrow an existing solver handle without creating or releasing it.
    //! Null/unbound means native. The context must outlive this backend and
    //! every descriptor/buffer using it, and remain bound to the same grid.
    explicit LaBackend(const DdlaContext* context);
    //! Releases the handles; collective over the bound grid.
    ~LaBackend();

    LaBackend(const LaBackend&) = delete;
    LaBackend& operator=(const LaBackend&) = delete;

#ifdef __MPI
    //! Create the handles of kind for the BLACS grid of dist; collective over
    //! dist.comm(). Binding again to the same grid and kind keeps the handles.
    //! Throws std::invalid_argument when the kind is not built or does not
    //! fit the grid (gpu needs a 1 x 1 grid), std::logic_error when buffers
    //! of the backend still exist, and std::runtime_error when the library
    //! fails to set up.
    void bind(const BlockCyclicDistribution& dist, LaKind kind);
#endif

    //! Destroy the owned handles and the workspace (collective over the
    //! bound grid), or detach a borrowed handle without releasing it. Safe
    //! when unbound. Throws std::logic_error while buffers of the backend
    //! exist.
    void release();

    bool is_bound() const
    {
        return bound_;
    }

    //! The bound kind; native when unbound.
    LaKind kind() const
    {
        return bound_ ? kind_ : LaKind::native;
    }

    //! BLACS context of the bound grid, or -1 when unbound.
    int ictxt() const
    {
        return ictxt_;
    }

    //! Implementation state for the LaConnector sources.
    struct Impl;
    Impl& impl() const;

  private:
    friend class LaBuffer;
    void check_no_buffers(const char* op) const;

    std::unique_ptr<Impl> impl_;
    LaKind kind_ = LaKind::native;
    int ictxt_ = -1;
    bool bound_ = false;
    //! LaBuffers allocated with this backend that still exist.
    mutable std::size_t buffers_ = 0;
};

//! A ScaLAPACK descriptor and the backend of its grid, as one value. A null
//! or unbound backend means native ScaLAPACK on host memory.
struct LaDesc
{
    int desc[9] = {0, -1, 0, 0, 1, 1, 0, 0, 1};
    const LaBackend* backend = nullptr;

    LaDesc() = default;
    //! A null backend means native ScaLAPACK.
    LaDesc(const int* descriptor, const LaBackend* la_backend);

    LaKind kind() const
    {
        return backend != nullptr ? backend->kind() : LaKind::native;
    }

    //! Whether the local block of a matrix with this descriptor lives in
    //! device memory.
    bool on_device() const
    {
        return la_kind_on_device(kind());
    }

    int ictxt() const
    {
        return desc[1];
    }
    int m() const
    {
        return desc[2];
    }
    int n() const
    {
        return desc[3];
    }
    int mb() const
    {
        return desc[4];
    }
    int nb() const
    {
        return desc[5];
    }
    int lld() const
    {
        return desc[8];
    }

#ifdef __MPI
    //! Local rows and columns this process stores (0 outside the grid).
    int local_rows() const;
    int local_cols() const;
    //! Elements of the local block, lld * local_cols (0 when it is empty).
    std::size_t local_size() const;
    //! Pivot entries an LU factorization of a matrix with this descriptor
    //! needs on this process (local rows + mb, as PxGETRF).
    std::size_t pivot_count() const;
#endif
};

} // namespace ModuleBase

#endif // ABACUS_SOURCE_BASE_MODULE_EXTERNAL_LA_LA_BACKEND_H
