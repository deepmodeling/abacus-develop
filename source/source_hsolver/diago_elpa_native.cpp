#include "diago_elpa_native.h"

#include "source_base/global_function.h"
#include "source_base/module_device/device.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_hsolver/module_genelpa/elpa_new.h"
#include "source_hsolver/module_linalg/matrix_block_ops.h"
#include "omp.h"

#include <stdexcept>
#include <string>

namespace hsolver
{
#ifdef __MPI
namespace
{
#if (defined(__CUDA) && ELPA_WITH_NVIDIA_GPU_VERSION) \
    || (defined(__ROCM) && ELPA_WITH_AMD_GPU_VERSION && !ELPA_WITH_NVIDIA_GPU_VERSION && ELPA_API_VERSION >= 20241103)
void check_gpu_status(const char* operation, const int status, const int device_id)
{
    if (status != ELPA_OK)
    {
        // The driver aborts MPI on a rank-local exception. Finalizing here can hang peers in ELPA.
        throw std::runtime_error(std::string("DiagoElpaNative: ELPA ") + operation + " failed on GPU "
                                 + std::to_string(device_id) + " with status " + std::to_string(status));
    }
}

void configure_gpu(elpa_t handle, const int device_id)
{
    int status = ELPA_OK;
#if defined(__CUDA) && ELPA_WITH_NVIDIA_GPU_VERSION
    elpa_set(handle, "nvidia-gpu", 1, &status);
    check_gpu_status("nvidia-gpu", status, device_id);
    elpa_set(handle, "real_kernel", ELPA_2STAGE_REAL_NVIDIA_GPU, &status);
    check_gpu_status("real_kernel", status, device_id);
#else
    elpa_set(handle, "amd-gpu", 1, &status);
    check_gpu_status("amd-gpu", status, device_id);
#endif
    elpa_set(handle, "use_gpu_id", device_id, &status);
    check_gpu_status("use_gpu_id", status, device_id);
    status = elpa_setup_gpu(handle);
    check_gpu_status("elpa_setup_gpu", status, device_id);
}
#else
void configure_gpu(elpa_t, const int)
{
    throw std::runtime_error("DiagoElpaNative: no compatible ELPA GPU backend in this build");
}
#endif
} // namespace

template <typename T>
MPI_Comm DiagoElpaNative<T>::setmpicomm()
{
    if (this->elpa_num_thread == -1)
    {
        return MPI_COMM_WORLD;
    }
    else
    {
        int _num = 0;
        MPI_Comm_size(MPI_COMM_WORLD, &_num);
        if (elpa_num_thread > _num || elpa_num_thread <= 0)
        {
            return MPI_COMM_WORLD;
        }
        else
        {
            lastmpinum++;
            int* _ranks = new int[elpa_num_thread];
            for (int i = 0; i < elpa_num_thread; i++)
            {
                _ranks[i] = (lastmpinum + i) % _num;
            }
            MPI_Group _tempgroup, _oldgroup;
            MPI_Comm_group(MPI_COMM_WORLD, &_oldgroup);
            MPI_Group_incl(_oldgroup, elpa_num_thread, _ranks, &_tempgroup);
            MPI_Comm _new_comm;
            MPI_Comm_create(MPI_COMM_WORLD, _tempgroup, &_new_comm);
            delete[] _ranks;
            return _new_comm;
        }
    }
}
#endif

#ifdef __MPI
template <typename T>
void DiagoElpaNative<T>::diag_pool(ModuleBase::MatrixBlock<T>& h_mat,
                                   ModuleBase::MatrixBlock<T>& s_mat,
                                   psi::Psi<T>& psi,
                                   Real* eigenvalue_in,
                                   MPI_Comm& comm)
{

    int device_id = -1;
    if (this->use_gpu)
    {
        device_id = base_device::DeviceContext::instance().get_device_id();
        if (device_id < 0)
        {
            throw std::runtime_error("DiagoElpaNative: GPU requested before DeviceContext initialization");
        }
    }

    ModuleBase::timer::start("DiagoElpaNative", "elpa_solve");

    int nev = this->nbands;
    int narows = h_mat.row;
    int nacols = h_mat.col;

    int cblacs_ctxt = h_mat.desc[1];
    int nFull = h_mat.desc[2];
    int nblk = h_mat.desc[4];
    // cout<<"parameters are passed\n";
    int nprows, npcols, myprow, mypcol;

    Cblacs_gridinfo(cblacs_ctxt, &nprows, &npcols, &myprow, &mypcol);
    std::vector<Real> eigen(this->nlocal, 0.0);
    std::vector<T> eigenvectors(narows * nacols);

    // The complex LCAO matrices follow the LAPACK UPLO='U' convention: only
    // their upper triangles are guaranteed to contain the Hermitian matrix.
    // ELPA's native generalized solver consumes both triangles, so complete
    // private Hermitian copies before the solve.
    std::vector<T> h_work;
    std::vector<T> s_work;
    T* h_elpa = h_mat.p;
    T* s_elpa = s_mat.p;
    int decomposed_state = this->overlap_factor;
    if (!std::is_same<T, double>::value)
    {
        h_work.resize(narows * nacols);
        s_work.resize(narows * nacols);
        auto h_full = h_mat;
        auto s_full = s_mat;
        h_full.p = h_work.data();
        s_full.p = s_work.data();
        copy_hermitian_upper(nFull, h_mat, h_full);
        copy_hermitian_upper(nFull, s_mat, s_full);
        h_elpa = h_full.p;
        s_elpa = s_full.p;
        decomposed_state = 0;
    }

    if (elpa_init(20210430) != ELPA_OK)
    {
        fprintf(stderr, "Error: ELPA API version not supported");
    }

    // elpa_init(20210430);
    int success = 0;
    elpa_t handle = elpa_allocate(&success);
#ifdef _OPENMP
    int num_threads = omp_get_max_threads();
#else
    int num_threads = 1;
#endif
    elpa_set(handle, "omp_threads", num_threads, &success);
    elpa_set(handle, "na", (int)nFull, &success);
    elpa_set(handle, "nev", (int)nev, &success);
    elpa_set(handle, "local_nrows", (int)narows, &success);
    elpa_set(handle, "local_ncols", (int)nacols, &success);
    elpa_set(handle, "nblk", (int)nblk, &success);
    elpa_set(handle, "mpi_comm_parent", (int)(MPI_Comm_c2f(comm)), &success);
    elpa_set(handle, "process_row", (int)myprow, &success);
    elpa_set(handle, "process_col", (int)mypcol, &success);
    elpa_set(handle, "blacs_context", (int)cblacs_ctxt, &success);
    elpa_setup(handle);
    elpa_set(handle, "solver", ELPA_SOLVER_1STAGE, &success);
    // Older ELPA Cannon kernels divide by the local eigenvector column count.
    // Choose the ScaLAPACK path on every rank if any process column is empty.
    if (nev <= (npcols - 1) * nblk)
    {
        elpa_set(handle, "cannon_for_generalized", 0, &success);
    }

    if (this->use_gpu)
    {
        try
        {
            configure_gpu(handle, device_id);
        }
        catch (...)
        {
            elpa_deallocate(handle, &success);
            elpa_uninit(&success);
            ModuleBase::timer::end("DiagoElpaNative", "elpa_solve");
            throw;
        }
    }

    elpa_generalized_eigenvectors(handle,
                                  h_elpa,
                                  s_elpa,
                                  eigen.data(),
                                  eigenvectors.data(),
                                  decomposed_state,
                                  &success);
    elpa_deallocate(handle, &success);
    elpa_uninit(&success);

    ModuleBase::timer::end("DiagoElpaNative", "elpa_solve");
    if (std::is_same<T, double>::value)
    {
        // for gamma only, the decomposed s_mat will be reused
        this->overlap_factor = 1;
    }
    else
    {
        // for k pointer, the decomposed s_mat can not be reused
        this->overlap_factor = 0;
    }

    const int inc = 1;
    BlasConnector::copy(this->nbands, eigen.data(), inc, eigenvalue_in, inc);
    const int size = psi.get_nbands() * psi.get_nbasis();
    BlasConnector::copy(size, eigenvectors.data(), inc, psi.get_pointer(), inc);
}
#endif

template <typename T>
void DiagoElpaNative<T>::diag(ModuleBase::MatrixBlock<T>& h_mat,
                              ModuleBase::MatrixBlock<T>& s_mat,
                              psi::Psi<T>& psi,
                              Real* eigenvalue_in)
{
    ModuleBase::TITLE("DiagoElpaNative", "diag");
#ifdef __MPI
    MPI_Comm COMM_DIAG = setmpicomm(); // set mpi_comm needed
    diag_pool(h_mat, s_mat, psi, eigenvalue_in, COMM_DIAG);
#else
    ModuleBase::WARNING_QUIT("DiagoElpaNative", "DiagoElpaNative only can be used with macro __MPI");
#endif
}

template class DiagoElpaNative<double>;
template class DiagoElpaNative<std::complex<double>>;

} // namespace hsolver
