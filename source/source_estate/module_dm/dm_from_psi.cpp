#include "dm_from_psi.h"

#include <algorithm>
#include <cassert>
#include <complex>
#include <cstddef>
#include <exception>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_psi/psi.h"

#ifdef __MPI
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#endif

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#include "source_base/module_external/ddla_device.h"

#include <ddla/ddla.h>
#endif

namespace module_dm
{
namespace
{
/**
 * @brief Conjugation wrapper with an exact TK return type
 *
 * std::conj(double) is an additional overload whose availability/return type
 * differs across standard libraries; these helpers guarantee that the Gamma-only
 * (TK = double) instantiation stays real instead of promoting to complex.
 */
inline double conj_value(const double x)
{
    return x;
}

inline std::complex<double> conj_value(const std::complex<double> x)
{
    return std::conj(x);
}

/**
 * @brief Build the weighted (and conjugated) left factor of the DM GEMM for one k-point
 *
 * wg_wfc(ib, iw) = factor_ib * conj(wfc(ib, iw)); for TK = double std::conj is
 * the identity, so the same template covers the Gamma-only case.
 *
 * The local-to-global band mapping is taken verbatim from the historical
 * cal_dm implementation: ib_global advances monotonically while scanning
 * ParaV->icloc(). A local band whose global index does not fall
 * into the columns of wg keeps the legacy factor 1.0 instead of 0.0.
 *
 * @param ParaV orbital distribution, provides icloc()
 * @param wg band weights for the current k-point
 * @param ik k-point index; wfc must already be fixed to it
 * @param wfc wavefunction block of the current k-point
 * @param wg_wfc preallocated buffer of the same (nbands_local, nbasis_local) shape
 */
template <typename TK>
void fill_weighted_wfc(const Parallel_Orbitals* ParaV,
                       const ModuleBase::matrix& wg,
                       const int ik,
                       const psi::Psi<TK>& wfc,
                       psi::Psi<TK>& wg_wfc)
{
    const int nbands_local = wfc.get_nbands();
    const int nbasis_local = wfc.get_nbasis();

    // Resolve every per-band factor first: the global-band scan is serial.
    std::vector<double> factor(nbands_local, 1.0);
    int ib_global = 0;
    for (int ib_local = 0; ib_local < nbands_local; ++ib_local)
    {
        while (ib_local != ParaV->para_2d().icloc(ib_global))
        {
            ++ib_global;
            if (ib_global >= wg.nc)
            {
                break;
            }
        }
        if (ib_global < wg.nc)
        {
            factor[ib_local] = wg(ik, ib_global);
        }
    }

    // Fuse the copy, the conjugation (complex case) and the weighting into one pass.
    // get_pointer() addresses the block selected by the caller's fix_k(); using the
    // three-argument operator() here would always address k-point block 0.
    const TK* wfc_block = wfc.get_pointer();
    TK* wg_wfc_block = wg_wfc.get_pointer();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int ib_local = 0; ib_local < nbands_local; ++ib_local)
    {
        // nbands_local*nbasis_local is about 2.8e10 for the issue #8342 case,
        // so the row offset must not be computed in int.
        const std::size_t offset = static_cast<std::size_t>(ib_local)
                                 * static_cast<std::size_t>(nbasis_local);
        const double factor_ib = factor[ib_local];
        for (int iw = 0; iw < nbasis_local; ++iw)
        {
            wg_wfc_block[offset + iw] = factor_ib * conj_value(wfc_block[offset + iw]);
        }
    }
}

#ifdef __MPI
/**
 * @brief Distributed GEMM: dmk = wg_wfc * wfc^T (column-major perspective)
 *
 * The row-major wavefunction wfc(ib, iw) is seen by the column-major BLAS as
 * its transpose. Using 'N' on the pre-conjugated wg_wfc and 'T' on wfc yields
 *     dmk(iw1, iw2) = sum_ib wg_wfc(ib, iw1) * wfc(ib, iw2),
 * i.e. the conjugation lives on the first index. 'C' must not be substituted
 * for 'T': 'T' and 'C' give identical operand dimensions, but 'C' additionally
 * conjugates the transposed operand, moving the conjugation to the second
 * index and producing the transpose of the stored conj-first DM block.
 *
 * @param ddla LibDDLA handle bound to the grid of the matrices, or nullptr for ScaLAPACK
 */
template <typename TK>
void gemm_dm(const psi::Psi<TK>& psi1,
             const psi::Psi<TK>& psi2,
             TK* dm_out,
             const int* desc_psi,
             const int* desc_dm,
             const ModuleBase::DdlaContext* ddla)
{
    const std::string timer_name = std::is_same<TK, double>::value ? "pdgemm" : "pzgemm";
    ModuleBase::timer::start("dmk_from_psi", timer_name);
    const TK one = 1.0;
    const TK zero = 0.0;
    const char n_char = 'N';
    const char t_char = 'T';
    const int nlocal = desc_dm[2];
    const int nbands = desc_psi[3];
    ModuleBase::ddla_linalg::gemm(ddla,
                                  n_char,
                             t_char,
                             nlocal,
                             nlocal,
                             nbands,
                                  one,
                             psi1.get_pointer(),
                             desc_psi,
                             psi2.get_pointer(),
                             desc_psi,
                                  zero,
                             dm_out,
                             desc_dm);
    ModuleBase::timer::end("dmk_from_psi", timer_name);
}
#else
/**
 * @brief Serial GEMM: dmk = wg_wfc * wfc^T, see the MPI overload for the 'T' rationale
 */
void gemm_dm(const psi::Psi<double>& psi1, const psi::Psi<double>& psi2, double* dm_out)
{
    const double one_float = 1.0;
    const double zero_float = 0.0;
    const int one_int = 1;
    const char n_char = 'N';
    const char t_char = 'T';
    const int nlocal = psi1.get_nbasis();
    const int nbands = psi1.get_nbands();
    BlasConnector::gemm_cm(n_char,
                           t_char,
                           nlocal,
                           nlocal,
                           nbands,
                           one_float,
                           psi1.get_pointer(),
                           nlocal,
                           psi2.get_pointer(),
                           nlocal,
                           zero_float,
                           dm_out,
                           nlocal);
}

void gemm_dm(const psi::Psi<std::complex<double>>& psi1,
             const psi::Psi<std::complex<double>>& psi2,
             std::complex<double>* dm_out)
{
    const std::complex<double> one_complex = {1.0, 0.0};
    const std::complex<double> zero_complex = {0.0, 0.0};
    const int one_int = 1;
    const char n_char = 'N';
    const char t_char = 'T';
    const int nlocal = psi1.get_nbasis();
    const int nbands = psi1.get_nbands();
    BlasConnector::gemm_cm(n_char,
                           t_char,
                           nlocal,
                           nlocal,
                           nbands,
                           one_complex,
                           psi1.get_pointer(),
                           nlocal,
                           psi2.get_pointer(),
                           nlocal,
                           zero_complex,
                           dm_out,
                           nlocal);
}
#endif

/**
 * @brief Fill the weighted wavefunction buffer and run the DM GEMM for one k-point
 *
 * @param wg_wfc reusable scratch buffer, shape (1, nbands_local, nbasis_local)
 * @param ddla LibDDLA handle for the GEMM, or nullptr for ScaLAPACK (unused in serial builds)
 */
template <typename TK>
void dmk_from_psi_impl(const Parallel_Orbitals* ParaV,
                      const ModuleBase::matrix& wg,
                      const int ik,
                      const psi::Psi<TK>& wfc,
                      TK* dmk_out,
                      psi::Psi<TK>& wg_wfc,
                      const ModuleBase::DdlaContext* ddla)
{
    wfc.fix_k(ik);
    fill_weighted_wfc(ParaV, wg, ik, wfc, wg_wfc);
#ifdef __MPI
    gemm_dm(wg_wfc, wfc, dmk_out, ParaV->desc_wfc, ParaV->para_2d().desc(), ddla);
#else
    (void)ddla;
    gemm_dm(wg_wfc, wfc, dmk_out);
#endif
}

/**
 * @brief Every k-point block of DM, see dm_from_psi()
 *
 * @param ddla LibDDLA handle for the GEMMs, or nullptr for ScaLAPACK
 */
template <typename TK, typename TR>
void dm_from_psi_impl(const Parallel_Orbitals* ParaV,
                      const ModuleBase::matrix& wg,
                      const psi::Psi<TK>& wfc,
                      DensityMatrix<TK, TR>& DM,
                      const ModuleBase::DdlaContext* ddla)
{
    assert(ParaV != nullptr);
    ModuleBase::TITLE("elecstate", "dm_from_psi");
    ModuleBase::timer::start("elecstate", "dm_from_psi");

    const int nbands_local = wfc.get_nbands();
    const int nbasis_local = wfc.get_nbasis();

    // Allocate the weighted-wavefunction scratch once and reuse it for every k-point.
    psi::Psi<TK> wg_wfc(1, nbands_local, nbasis_local, nbasis_local, true);

        for (int ik = 0; ik < wfc.get_nk(); ++ik)
        {
        TK* dmk_pointer = DM.get_dmk_ptr(ik);
        dmk_from_psi_impl(ParaV, wg, ik, wfc, dmk_pointer, wg_wfc, ddla);
    }
    ModuleBase::timer::end("elecstate", "dm_from_psi");
}

#ifdef __MPI
template <typename TK>
using ResidentMatrix = ModuleBase::ddla_linalg::ResidentMatrix<TK>;

/**
 * @brief Band factors of every k-point, factor[ik * nbands + ib]
 *
 * wg(ik, ib), and the legacy factor 1.0 for a band beyond the columns of wg,
 * as fill_weighted_wfc() resolves them.
 */
std::vector<double> band_factors(const ModuleBase::matrix& wg, const int nks, const int nbands)
{
    std::vector<double> factor(static_cast<std::size_t>(nks) * nbands, 1.0);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < nbands && ib < wg.nc; ++ib)
        {
            factor[static_cast<std::size_t>(ik) * nbands + ib] = wg(ik, ib);
        }
    }
    return factor;
}

#ifdef __DDLA
// Negate the imaginary parts of count complex numbers in the handle's memory:
// the doubles at odd offsets. Real numbers are left as they are.
void conjugate(const ddla::DdlaHandle_t& handle, double* data, const std::size_t count)
{
    (void)handle;
    (void)data;
    (void)count;
}

void conjugate(const ddla::DdlaHandle_t& handle, std::complex<double>* data, const std::size_t count)
{
    if (count == 0)
    {
        return;
    }
    const double minus_one = -1.0;
    const int stride = 2;
    ddla::scal(handle, static_cast<int>(count), minus_one, reinterpret_cast<double*>(data) + 1, stride);
}
#endif // __DDLA

/**
 * @brief weighted = conj(wfc) * diag(factor), in the backend of wfc
 *
 * The resident counterpart of fill_weighted_wfc(). factor holds the factors
 * of all nbands global bands, factor_backend the same values in the memory of
 * the context of wfc (equal to factor without a context).
 */
template <typename TK>
void weight_resident_wfc(const ResidentMatrix<TK>& wfc,
                         const double* factor,
                         const double* factor_backend,
                         ResidentMatrix<TK>& weighted)
{
    const int* desc = wfc.desc();
    const int nlocal = desc[2];
    const int nbands = desc[3];
    const ModuleBase::DdlaContext* ddla = wfc.context();
    if (ddla == nullptr)
    {
        int nprow = 0;
        int npcol = 0;
        int myrow = 0;
        int mycol = 0;
        Cblacs_gridinfo(desc[1], &nprow, &npcol, &myrow, &mycol);
        const int nrow = numroc_(&desc[2], &desc[4], &myrow, &desc[6], &nprow);
        const int ncol = numroc_(&desc[3], &desc[5], &mycol, &desc[7], &npcol);
        const int lld = desc[8];
        const int nb = desc[5];
        const TK* source = wfc.data();
        TK* target = weighted.data();
        for (int jl = 0; jl < ncol; ++jl)
        {
            // Global band of local column jl.
            const int ib = ((jl / nb) * npcol + (mycol - desc[7] + npcol) % npcol) * nb + jl % nb;
            const double factor_ib = factor[ib];
            const std::size_t offset = static_cast<std::size_t>(jl) * lld;
            for (int il = 0; il < nrow; ++il)
            {
                target[offset + il] = factor_ib * conj_value(source[offset + il]);
            }
        }
        return;
    }
#ifdef __DDLA
    const ddla::DdlaHandle_t& handle = ddla->handle();
    const char right = 'R';
    const int unit_stride = 1;
    ddla::pdgmm(handle, right, nlocal, nbands, wfc.data(), desc, factor_backend, unit_stride, weighted.data(), desc);
    conjugate(handle, weighted.data(), ModuleBase::ddla_device::local_size(desc));
#else
    (void)nlocal;
    (void)nbands;
    (void)factor_backend;
    ModuleBase::WARNING_QUIT("module_dm::dm_from_psi", "ABACUS is built without LibDDLA support!");
#endif
}

/**
 * @brief Every k-point block of DM from wavefunctions in the memory of their backend
 *
 * dmk = weighted * wfc^T with weighted = conj(wfc) diag(wg), see gemm_dm()
 * for the 'T' convention; only dmk is copied to the host.
 */
template <typename TK, typename TR>
void dm_from_resident_impl(const Parallel_Orbitals* ParaV,
                           const ModuleBase::matrix& wg,
                           const std::vector<ResidentMatrix<TK>>& wfc,
                           DensityMatrix<TK, TR>& DM)
{
    assert(ParaV != nullptr);
    ModuleBase::TITLE("elecstate", "dm_from_psi");
    ModuleBase::timer::start("elecstate", "dm_from_psi");
    if (wfc.empty())
    {
        ModuleBase::timer::end("elecstate", "dm_from_psi");
        return;
    }
    const ModuleBase::DdlaContext* ddla = wfc[0].context();
    const int* desc_wfc = wfc[0].desc();
    const int* desc_dm = ParaV->para_2d().desc();
    const int nlocal = desc_dm[2];
    const int nbands = desc_wfc[3];
    const int nks = static_cast<int>(wfc.size());
    const std::vector<double> factor = band_factors(wg, nks, nbands);
    const double* factor_backend = factor.data();
    try
    {
#ifdef __DDLA
        // The band factors are copied to the handle's memory once; the host
        // copy stays alive until the last density-matrix block is copied back.
        std::unique_ptr<ddla::vector<double>> factor_device;
        if (ddla != nullptr)
        {
            factor_device.reset(new ddla::vector<double>(ddla->handle(), factor.size()));
            const std::size_t bytes = factor.size() * sizeof(double);
            ddla::DDLA_CHECK(ddla::ddlaMemcpy(ddla->handle(), factor_device->data(), factor.data(), bytes));
            factor_backend = factor_device->data();
        }
#endif
        ResidentMatrix<TK> weighted(ddla, desc_wfc);
        const std::string timer_name = std::is_same<TK, double>::value ? "pdgemm" : "pzgemm";
        for (int ik = 0; ik < nks; ++ik)
        {
            if (wfc[ik].context() != ddla || !std::equal(desc_wfc, desc_wfc + 9, wfc[ik].desc()))
            {
                ModuleBase::WARNING_QUIT("module_dm::dm_from_psi",
                                         "the wavefunctions of the k-points have different contexts or layouts");
            }
            const std::size_t offset = static_cast<std::size_t>(ik) * nbands;
            weight_resident_wfc(wfc[ik], factor.data() + offset, factor_backend + offset, weighted);

            TK* dmk_pointer = DM.get_dmk_ptr(ik);
            ResidentMatrix<TK> dmk(ddla, dmk_pointer, desc_dm, false);
            const char n_char = 'N';
            const char t_char = 'T';
            ModuleBase::timer::start("dmk_from_psi", timer_name);
            ModuleBase::ddla_linalg::gemm(n_char, t_char, nlocal, nlocal, nbands, 1.0, weighted, wfc[ik], 0.0, dmk);
            ModuleBase::timer::end("dmk_from_psi", timer_name);
            dmk.copy_to_host(dmk_pointer);
        }
    }
    catch (const std::exception& e)
    {
        const std::string message = std::string("density matrix from resident wavefunctions failed: ") + e.what();
        ModuleBase::WARNING_QUIT("module_dm::dm_from_psi", message);
    }
    ModuleBase::timer::end("elecstate", "dm_from_psi");
}
#endif // __MPI
} // namespace

// for Gamma-Only case where DMK is double
void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const psi::Psi<double>& wfc,
                module_dm::DensityMatrix<double, double>& DM)
{
    dm_from_psi_impl(ParaV, wg, wfc, DM, nullptr);
}

template <typename TR>
void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const psi::Psi<std::complex<double>>& wfc,
                module_dm::DensityMatrix<std::complex<double>, TR>& DM)
{
    dm_from_psi_impl(ParaV, wg, wfc, DM, nullptr);
}

void dmk_from_psi(const Parallel_Orbitals* ParaV,
                 const ModuleBase::matrix& wg,
                 const int ik,
                 const psi::Psi<double>& wfc,
                 double* dmk_out)
{
    assert(ParaV != nullptr);
    assert(dmk_out != nullptr);
    assert(ik >= 0 && ik < wfc.get_nk());

    psi::Psi<double> wg_wfc(1, wfc.get_nbands(), wfc.get_nbasis(), wfc.get_nbasis(), true);
    dmk_from_psi_impl(ParaV, wg, ik, wfc, dmk_out, wg_wfc, nullptr);
}

void dmk_from_psi(const Parallel_Orbitals* ParaV,
                 const ModuleBase::matrix& wg,
                 const int ik,
                 const psi::Psi<std::complex<double>>& wfc,
                 std::complex<double>* dmk_out)
{
    assert(ParaV != nullptr);
    assert(dmk_out != nullptr);
    assert(ik >= 0 && ik < wfc.get_nk());

    psi::Psi<std::complex<double>> wg_wfc(1,
                                          wfc.get_nbands(),
                                          wfc.get_nbasis(),
                                          wfc.get_nbasis(),
                                          true);
    dmk_from_psi_impl(ParaV, wg, ik, wfc, dmk_out, wg_wfc, nullptr);
}

template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const psi::Psi<std::complex<double>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, std::complex<double>>& DM);
template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const psi::Psi<std::complex<double>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, double>& DM);

void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const psi::Psi<double>& wfc,
                module_dm::DensityMatrix<double, double>& DM,
                const ModuleBase::DdlaContext* ddla)
{
    dm_from_psi_impl(ParaV, wg, wfc, DM, ddla);
}

template <typename TR>
void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const psi::Psi<std::complex<double>>& wfc,
                module_dm::DensityMatrix<std::complex<double>, TR>& DM,
                const ModuleBase::DdlaContext* ddla)
{
    dm_from_psi_impl(ParaV, wg, wfc, DM, ddla);
}

template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const psi::Psi<std::complex<double>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, std::complex<double>>& DM,
                         const ModuleBase::DdlaContext* ddla);
template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const psi::Psi<std::complex<double>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, double>& DM,
                         const ModuleBase::DdlaContext* ddla);
#ifdef __MPI
void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const std::vector<ModuleBase::ddla_linalg::ResidentMatrix<double>>& wfc,
                module_dm::DensityMatrix<double, double>& DM)
{
    dm_from_resident_impl(ParaV, wg, wfc, DM);
}

template <typename TR>
void dm_from_psi(const Parallel_Orbitals* ParaV,
                const ModuleBase::matrix& wg,
                const std::vector<ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>>& wfc,
                module_dm::DensityMatrix<std::complex<double>, TR>& DM)
{
    dm_from_resident_impl(ParaV, wg, wfc, DM);
}

template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const std::vector<ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, std::complex<double>>& DM);
template void dm_from_psi(const Parallel_Orbitals* ParaV,
                         const ModuleBase::matrix& wg,
                         const std::vector<ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>>& wfc,
                         module_dm::DensityMatrix<std::complex<double>, double>& DM);
#endif // __MPI
} // namespace module_dm
