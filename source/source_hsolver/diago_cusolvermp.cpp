#ifdef __CUSOLVERMP

#include "diago_cusolvermp.h"

#include "source_base/matrix_block.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "kernels/cusolvermp_context.h"
#include "source_base/module_device/device_check.h"
#include "source_base/parallel_reduce.h"
#include <complex>
extern "C"
{
#include "source_hsolver/module_genelpa/cblacs.h"
}
#include <algorithm>
#include <array>
#include <memory>

using complex = std::complex<double>;

namespace hsolver
{
namespace
{
#ifdef __CUBLASMP
CublasmpContext* active_cublasmp_context = nullptr;
#endif

template <typename T>
struct SolverContext
{
    std::unique_ptr<Diag_CusolverMP_gvd<T>> solver;
    std::array<int, 9> descriptor{};
    std::array<int, 4> grid{};
    std::size_t rows = 0;
    std::size_t cols = 0;
    int device = -1;

    void release()
    {
        if (solver)
        {
            int current = -1;
            CHECK_CUDA(cudaGetDevice(&current));
            CHECK_CUDA(cudaSetDevice(device));
            solver.reset();
            CHECK_CUDA(cudaSetDevice(current));
        }
    }
};

template <typename T>
SolverContext<T>*& cached_context()
{
    // Non-owning: exit() must not run distributed cleanup on just one rank.
    static SolverContext<T>* context = nullptr;
    return context;
}

template <typename T>
Diag_CusolverMP_gvd<T>& get_solver(const ModuleBase::MatrixBlock<T>& h)
{
    SolverContext<T>& context = *cached_context<T>();
    int device = -1;
    CHECK_CUDA(cudaGetDevice(&device));
    std::array<int, 4> grid{};
    Cblacs_gridinfo(h.desc[1], &grid[0], &grid[1], &grid[2], &grid[3]);
    int rebuild = !context.solver || context.rows != h.row || context.cols != h.col
                  || context.device != device || context.grid != grid
                  || !std::equal(context.descriptor.begin(), context.descriptor.end(), h.desc);
    // All ranks must create or release the distributed grid together.
    Parallel_Reduce::reduce_max(rebuild);
    if (rebuild)
    {
        context.release();
        context.solver.reset(new Diag_CusolverMP_gvd<T>(MPI_COMM_WORLD, h.row, h.col, h.desc));
        std::copy_n(h.desc, context.descriptor.size(), context.descriptor.begin());
        context.rows = h.row;
        context.cols = h.col;
        context.device = device;
        context.grid = grid;
    }
    return *context.solver;
}
} // namespace

struct CusolvermpContextScope::State
{
    SolverContext<double> real;
    SolverContext<complex> complex_values;
#ifdef __CUBLASMP
    CublasmpContext distributed_algebra;
#endif
};

#ifdef __CUBLASMP
CublasmpContext* cublasmp_context()
{
    return active_cublasmp_context;
}
#endif

CusolvermpContextScope::CusolvermpContextScope()
{
    state_.reset(new State());
#ifdef __CUBLASMP
    active_cublasmp_context = &state_->distributed_algebra;
#endif
    cached_context<double>() = &state_->real;
    cached_context<complex>() = &state_->complex_values;
}

CusolvermpContextScope::~CusolvermpContextScope()
{
#ifdef __CUBLASMP
    active_cublasmp_context = nullptr;
#endif
    release_cusolvermp_contexts();
    cached_context<double>() = nullptr;
    cached_context<complex>() = nullptr;
}

void release_cusolvermp_contexts()
{
    if (cached_context<double>() != nullptr)
    {
        cached_context<double>()->release();
    }
    if (cached_context<complex>() != nullptr)
    {
        cached_context<complex>()->release();
    }
}

template <typename T>
static void solve_eigenproblem(Diag_CusolverMP_gvd<T>& solver,
                               T* h,
                               T* s,
                               typename GetTypeReal<T>::type* eigenvalues,
                               T* eigenvectors)
{
    ModuleBase::timer::start("DiagoCusolverMP", "Diag_CusolverMP_gvd");
    solver.generalized_eigenvector(h, s, eigenvalues, eigenvectors);
    ModuleBase::timer::end("DiagoCusolverMP", "Diag_CusolverMP_gvd");
}

template <typename T>
void DiagoCusolverMP<T>::diag(ModuleBase::MatrixBlock<T>& h_mat,
                              ModuleBase::MatrixBlock<T>& s_mat,
                              psi::Psi<T>& psi,
                              Real* eigenvalue_in)
{
    ModuleBase::TITLE("DiagoCusolverMP", "diag");
#ifdef __CUBLASMP
    if (active_cublasmp_context)
    {
        active_cublasmp_context->release();
    }
#endif

    std::vector<Real> eigen(this->nlocal, 0.0);
    std::vector<T> eigenvectors(h_mat.row * h_mat.col);

    if (cached_context<T>() != nullptr)
    {
        Diag_CusolverMP_gvd<T>& solver = get_solver(h_mat);
        solve_eigenproblem(solver, h_mat.p, s_mat.p, eigen.data(), eigenvectors.data());
    }
    else
    {
        Diag_CusolverMP_gvd<T> es(MPI_COMM_WORLD, h_mat.row, h_mat.col, h_mat.desc);
        solve_eigenproblem(es, h_mat.p, s_mat.p, eigen.data(), eigenvectors.data());
    }
    const int inc = 1;
    BlasConnector::copy(this->nbands, eigen.data(), inc, eigenvalue_in, inc);
    const int size = psi.get_nbands() * psi.get_nbasis();
    BlasConnector::copy(size, eigenvectors.data(), inc, psi.get_pointer(), inc);
}
template class DiagoCusolverMP<double>;
template class DiagoCusolverMP<complex>;

} // namespace hsolver

#endif
