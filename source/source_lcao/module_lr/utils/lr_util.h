#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_H
#define ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_H

#include <cstddef>
#include <complex>
#include <vector>
#include <utility>
#include "source_base/matrix.h"
#include "source_base/complexmatrix.h"
#include "source_base/parallel_blkcyc.h"
#include "source_psi/psi.h"
#include <ATen/core/tensor.h>
#include <ATen/ops/linalg_op.h>
#include <set>

class UnitCell;
namespace ModuleBase
{
class DdlaContext;
}

using DAT = container::DataType;
using DEV = container::DeviceType;

#ifndef TO_COMPLEX_H
#define TO_COMPLEX_H
template <typename T> struct ToComplex;
template <> struct ToComplex<double> { using type = std::complex<double>; };
template <> struct ToComplex<std::complex<double>> { using type = std::complex<double>; };
template <> struct ToComplex<float> { using type = std::complex<float>; };
template <> struct ToComplex<std::complex<float>> { using type = std::complex<float>; };
#endif

namespace LR_Util
{
    /// Existing HSE sigma floor (bohr^-8), shared by LR and the GS fallback.
    double hse_sigma_floor();

    /// Sum k-point spin populations before rounding; count each pool only once.
    int spin_population_difference(const ModuleBase::matrix& wg, int kpar, int rank_in_pool);

    /// Reject unsupported NLCC force requests after pseudopotentials have been loaded.
    void check_force_pp(const UnitCell& cell, bool cal_force, const std::string& calculation);

    /// Preserve signed sigma invariants except for the existing HSE06 stabilization.
    const std::vector<double>& prepare_xc_sigma(const std::vector<double>& sigma,
                                               bool is_hse06,
                                               std::vector<double>& hse_buffer);

    /**
     * @brief Prepare stabilized sigma and its componentwise derivative.
     * @param[in] sigma LibXC sigma invariants, in bohr^-8, in native spin layout.
     * @param[in] is_hse06 Whether to apply the existing HSE LR stabilization.
     * @param[out] hse_buffer Owned stabilized values; unused for other kernels.
     * @param[out] jacobian Derivatives of stabilized values with respect to raw
     * sigma. Empty means identity; the clipped branch uses zero, including the
     * nondifferentiable junction itself.
     * @return A borrowed reference to sigma or hse_buffer, valid while its owner lives.
     */
    const std::vector<double> &prepare_xc_sigma(
        const std::vector<double> &sigma,
        bool is_hse06,
        std::vector<double> &hse_buffer,
        std::vector<double> &jacobian);

    /// =====================PHYSICS====================
    /// @brief the xc kernels that carry an exact-exchange (EXX) term
    ///
    /// Membership here says only *that* the kernel has an EXX part, never *which* Coulomb
    /// operator that part uses. The operator is the general range-separated form
    /// $v_1(r)=[\alpha+\beta\,\mathrm{erfc}(\mu r)]/r$, and it is built from
    /// `coulomb_param`, which `input_conv` fills from `dft_functional` plus
    /// `exx_fock_alpha` ($\alpha$), `exx_erfc_alpha` ($\beta$) and `exx_erfc_omega` ($\mu$).
    /// Its overall weight reaches this module as `exx_info.info_global.hybrid_alpha`
    /// ($=\max(|\alpha|,|\beta|)$, the factor by which `coulomb_param` was normalized).
    inline const std::set<std::string>& hybrid_xc_list()
    {
        static const std::set<std::string> l = { "hf", "hse", "pbe0", "b3lyp",
            "cam_pbeh", "lc_pbe", "lc_wpbe", "lrc_wpbe", "lrc_wpbeh" };
        return l;
    }

    /// @brief check if the xc functional has local xc kernel
    inline bool has_local_xc(const std::string& name)
    {
        if (std::set<std::string>({"lda", "pwlda", "pbe"}).count(name))
        {
            return true;
        }
        // Every hybrid but pure HF keeps a semilocal remainder: the KS exchange left over after
        // the EXX part is taken out, $(1-\alpha)E_x^\text{KS-LR}+[1-(\alpha+\beta)]E_x^
        // \text{KS-SR}$. libxc returns exactly that once `f_xc_libxc` hands the functional its
        // external parameters, so no per-functional code is needed here -- only the name.
        return name != "hf" && hybrid_xc_list().count(name);
    }

    /// @brief calculate the number of electrons
    /// @tparam TCell
    /// @param ucell
    template <typename TCell>
    int cal_nelec(const TCell& ucell);

    /// @brief calculate the number of occupied orbitals
    /// @param nelec
    int cal_nocc(int nelec);

    /// Largest occupied spin channel; nelec already includes the charge correction.
    int cal_nocc(double nelec, int nspin, int nupdown);

    /// Retain a positive user window, otherwise use all occupied orbitals.
    int cal_nocc_window(int requested_nocc, int nocc_max);

    /// Diagnose resolved force windows without modifying X, Z or their energies.
    std::string force_window_warning(int basis_size, int gs_bands, int skipped_occupied,
        const std::vector<int>& x_virtual, const std::vector<int>& z_virtual);

    /// @brief  set the index map: ix to (ic, iv) and vice versa
    /// by diagonal traverse the c-v pairs
    /// leftdown -> rightup for mode 0, rightup -> leftdown for mode 1
    /// @param mode  0: homo-1 -> lumo first; 1: homo -> lumo+1 first
    /// @param nc number of occupied bands
    /// @param nv number of virtual bands
    /// @return [iciv2ix, ix2iciv]
    std::pair<ModuleBase::matrix, std::vector<std::pair<int, int>>>
        set_ix_map_diagonal(bool mode, int nc, int nv);

    // Operators to calculate xc kernel have been moved into lr_util_xc.hpp.
    /// =================ALGORITHM====================

    inline double inner_product(const double* vec1, const double* vec2, const int& size)
    {
        double result = 0.0;
        for (int i = 0; i < size; ++i)
        {
            result += vec1[i] * vec2[i];
        }
        return result;
    }

    inline std::complex<double> inner_product(const std::complex<double>* vec1,
                                              const std::complex<double>* vec2,
                                              const int& size)
    {
        std::complex<double> result = 0.0;
        for (int i = 0; i < size; ++i)
        {
            result += std::conj(vec1[i]) * vec2[i];
        }
        return result;
    }

    //====== newers and deleters========
    /// @brief  delete 2d pointer
    template <typename T>
    void _deallocate_2order_nested_ptr(T** p2, size_t size);
    /// @brief  new 2d pointer
    template <typename T>
    void _allocate_2order_nested_ptr(T**& p2, size_t size1, size_t size2);

    template<typename T> ct::Tensor newTensor(const ct::TensorShape& shape)
    {
        return ct::Tensor(ct::DataTypeToEnum<T>::value, ct::DeviceTypeToEnum<base_device::DEVICE_CPU>::value, shape);
    }

    ///================ BLAS ======================
    /// calculate (A+A^T)/2
    template<typename T>
    void matsym(const T* in, const int n, T* out);
    /// calculate (A+A^T)/2 (in-place version)
    template<typename T>
    void matsym(T* inout, const int n);
#ifdef __MPI
    // The 2D block-cyclic versions transpose on LibDDLA when ddla is not null
    // (a handle bound to the grid of pmat), otherwise on ScaLAPACK.
    template<typename T>
    void matsym(const ModuleBase::DdlaContext* ddla, const T* in, const int n, const Parallel_Blkcyclic& pmat, T* out);
    template<typename T>
    void matsym(const ModuleBase::DdlaContext* ddla, T* inout, const int n, const Parallel_Blkcyclic& pmat);
    template<typename T>
    void mattrans(const ModuleBase::DdlaContext* ddla, const T* in, const int n, const Parallel_Blkcyclic& pmat, T* out);
    template<typename T>
    void mattrans(const ModuleBase::DdlaContext* ddla, T* inout, const int n, const Parallel_Blkcyclic& pmat);

    // calculate (A-A^T)/2 (in-place version)
    template<typename T>
    void matantisym(const ModuleBase::DdlaContext* ddla, T* inout, const int n, const Parallel_Blkcyclic& pmat);
#endif
    /// ddla: LibDDLA handle bound to the grid of pmat for the transpose, or null for ScaLAPACK
    template<typename T>
    bool is_hermitian(const ModuleBase::DdlaContext* ddla, const T* mat, const Parallel_Blkcyclic& pmat, const double threshold, const int my_rank);

    template<typename T>
    bool is_symmetric(const ModuleBase::DdlaContext* ddla, const T* mat, const Parallel_Blkcyclic& pmat, const double threshold, const int my_rank);

    ///===================Psi wrapper=================
    /// psi(nk=1, nbands=nb, nk * nbasis) -> psi(nb, nk, nbasis) without memory copy
    template<typename T, typename Device>
    psi::Psi<T, Device> k1_to_bfirst_wrapper(const psi::Psi<T, Device>& psi_kfirst, int nk_in, int nbasis_in);
    ///  psi(nb, nk, nbasis) -> psi(nk=1, nbands=nb, nk * nbasis)  without memory copy
    template<typename T, typename Device>
    psi::Psi<T, Device> bfirst_to_k1_wrapper(const psi::Psi<T, Device>& psi_bfirst);

    ///=================2D-block Parallel===============
    // pack the process to setup 2d divion reusing blacs_ctxt of a new 2d-matrix
    void setup_2d_division(Parallel_Blkcyclic& pv, int nb, int gr, int gc);

    /// @brief assign global X to 2d-matrix, its col is band(excition state), and row is { spin, k-point, occ, virt }
    /// @attention pX is 2d-blocked as {occ, virt}, this assignment is used to calculate transition density matrix c_b X_{bj} c_j
    template <typename T>
    void global2local_X(T* local_X, const T* global_X, const int nband, const int nk,
        const std::vector<int>& nocc, const std::vector<int>& nvirt, const std::vector<Parallel_Blkcyclic>& pX,
        const bool openshell);
#ifdef __MPI
    // pack the process to setup 2d divion reusing blacs_ctxt of an existing 2d-matrix
    void setup_2d_division(Parallel_Blkcyclic& pv, int nb, int gr, int gc, const int& blacs_ctxt_in);

    /// @brief Struct to get MPI_traits for different data types
    template <typename T>
    struct MPIType {
        static MPI_Datatype value() { return MPI_DATATYPE_NULL; }
    };
    template <>
    struct MPIType<int> {
        static MPI_Datatype value() { return MPI_INT; }
    };
    template <>
    struct MPIType<double> {
        static MPI_Datatype value() { return MPI_DOUBLE; }
    };
    template <>
    struct MPIType<std::complex<double>> {
        static MPI_Datatype value() { return MPI_DOUBLE_COMPLEX; }
    };
    /// @brief assign X in pA to X in pX
    template <typename T>
    void pA2pX(T* X_pX, const T* X_pA, const int nband, const int nk,
        const std::vector<int>& nocc, const std::vector<int>& nvirt,
        const std::vector<Parallel_Blkcyclic>& pX, const Parallel_Blkcyclic& pA,
        const int row_offset, const int col_offset, const bool openshell,
        const int my_rank, const int nproc);

    /// @brief  gather 2d matrix to full matrix
    /// the defination of row and col is consistent with setup_2d_division
    template <typename T>
    void gather_2d_to_full(const Parallel_Blkcyclic& pv, const T* submat, T* fullmat,
        const bool row_major, const std::size_t global_nrow, const std::size_t global_ncol);

    /// @brief  scatter full matrix to 2d block-cyclic distributed matrix
    template <typename T>
    void scatter_full_to_2d(const Parallel_Blkcyclic& pv, const T* fullmat, T* submat, const bool col_first = false);
#endif

    ///=================diago-lapack====================
    /// @brief  diagonalize a hermitian matrix
    template<typename T>
    void diag_lapack(const int& n, T* mat, double* eig);

    /// @brief  diagonalize a general matrix
    template<typename T>
    void diag_lapack_nh(const int& n, T* mat, std::complex<double>* eig);
    ///================linear-solver-lapack==============
    /// @brief  solve linear equations Ax=b using LAPACK
    template<typename T>
    int lapack_linear_solver(const T* A, T* x, const T* b, const int n, const int nrhs);
    ///=================string option====================
    std::string tolower(const std::string& str);
    std::string toupper(const std::string& str);
}
///=================operators======================= (should ot in namespace LR_Util)
template<typename T>
std::vector<T> operator+(const std::vector<T>& a, const std::vector<T>& b)
{
    const int maxsize = std::max(a.size(), b.size());
    const int minsize = std::min(a.size(), b.size());
    std::vector<T> c(maxsize);
    for (int i = 0; i < minsize; ++i)
    {
        c[i] = a[i] + b[i];
    }
    for (int i = minsize; i < maxsize; ++i)
    {
        c[i] = (a.size() > b.size() ? a[i] : b[i]);
    }
    return c;
}
#include "lr_util.hpp"

#endif // ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_H
