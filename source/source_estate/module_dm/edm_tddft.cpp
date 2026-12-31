#include "edm_tddft.h"

#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <algorithm>
#include <cassert>
#include <vector>

namespace module_dm
{
// use the original formula (Hamiltonian matrix) to calculate energy density matrix
void edm_tddft(const Parallel_Blkcyclic& layout,
               const ModuleBase::MatrixBlock<std::complex<double>>& h_mat,
               const ModuleBase::MatrixBlock<std::complex<double>>& s_mat,
               std::complex<double>* dmk,
               ModuleBase::ComplexMatrix& edmk,
               EdmForm form)
{
    ModuleBase::TITLE("elecstate", "edm_tddft");
    ModuleBase::timer::start("TD_Efficiency", "edm_tddft");

    // Scalapack getrf/getri/gemm/tranc below take the GLOBAL matrix
    // dimension; using a local row count would truncate the operations.
    const int nlocal = layout.nrglb();
    assert(nlocal >= 0);

#ifdef __MPI
    const std::size_t nloc = layout.size();
    const int ncol = layout.ncloc();
    const int nrow = layout.nrloc();

    edmk.create(ncol, nrow);
    // A rank with no local entries still participates in the distributed
    // inverse and products. Give the Fortran calls addressable storage
    // without changing the logical shapes or the const input matrices.
    const std::size_t length = nloc ? nloc : std::max({1, nrow, ncol});
    std::vector<std::complex<double>> Sinv_vec(length);
    std::vector<std::complex<double>> tmp_vec(length);
    std::vector<std::complex<double>> padding(nloc ? 0 : 3 * length);
    const std::complex<double>* h = nloc ? h_mat.p : padding.data();
    const std::complex<double>* density = nloc ? dmk : padding.data() + length;
    std::complex<double>* output = nloc ? edmk.c : padding.data() + 2 * length;
    std::complex<double>* Sinv = Sinv_vec.data();
    std::complex<double>* tmp = tmp_vec.data();

    if (nloc) { std::copy_n(s_mat.p, nloc, Sinv); }

    // PZGETRF and PZGETRI require LOCr(M_A) + MB_A, independent of LOCc(N_A).
    const std::size_t pivot_size = static_cast<std::size_t>(nrow) + layout.nb();
    std::vector<int> ipiv(pivot_size, 0);
    int info = 0;
    const int one_int = 1;

    ScalapackConnector::getrf(nlocal, nlocal, Sinv, one_int, one_int, layout.desc(), ipiv.data(), &info);

    int lwork = -1;
    int liwork = -1;

    // if lwork == -1, then the size of work is (at least) of length 1.
    std::vector<std::complex<double>> work(1, 0);

    // if liwork = -1, then the size of iwork is (at least) of length 1.
    std::vector<int> iwork(1, 0);

    ScalapackConnector::getri(nlocal,
                              Sinv,
                              one_int,
                              one_int,
                              layout.desc(),
                              ipiv.data(),
                              work.data(),
                              &lwork,
                              iwork.data(),
                              &liwork,
                              &info);

    lwork = std::max(1, static_cast<int>(work[0].real()));
    work.resize(lwork, 0);
    liwork = std::max(1, iwork[0]);
    iwork.resize(liwork, 0);

    ScalapackConnector::getri(nlocal,
                              Sinv,
                              one_int,
                              one_int,
                              layout.desc(),
                              ipiv.data(),
                              work.data(),
                              &lwork,
                              iwork.data(),
                              &liwork,
                              &info);

    const char N_char = 'N';
    const std::complex<double> one_complex = {1.0, 0.0};
    const std::complex<double> zero_complex = {0.0, 0.0};
    const std::complex<double> half_complex = {0.5, 0.0};

    // tmp = Sinv * H
    ScalapackConnector::gemm(N_char,
                             N_char,
                             nlocal,
                             nlocal,
                             nlocal,
                             one_complex,
                             Sinv,
                             one_int,
                             one_int,
                             layout.desc(),
                             h,
                             one_int,
                             one_int,
                             layout.desc(),
                             zero_complex,
                             tmp,
                             one_int,
                             one_int,
                             layout.desc());

    // X = (Sinv * H) P
    ScalapackConnector::gemm(N_char,
                             N_char,
                             nlocal,
                             nlocal,
                             nlocal,
                             one_complex,
                             tmp,
                             one_int,
                             one_int,
                             layout.desc(),
                             density,
                             one_int,
                             one_int,
                             layout.desc(),
                             zero_complex,
                             output,
                             one_int,
                             one_int,
                             layout.desc());

    if (form == EdmForm::Hermitian)
    {
        // PZTRANC needs a separate source for the distributed adjoint.
        if (nloc) { std::copy_n(output, nloc, tmp); }
        ScalapackConnector::tranc(nlocal,
                                  nlocal,
                                  half_complex,
                                  tmp,
                                  one_int,
                                  one_int,
                                  layout.desc(),
                                  half_complex,
                                  output,
                                  one_int,
                                  one_int,
                                  layout.desc());
    }

#else
    // for serial version
    edmk.create(layout.ncloc(), layout.nrloc());
    ModuleBase::ComplexMatrix Sinv(nlocal, nlocal);
    ModuleBase::ComplexMatrix Htmp(nlocal, nlocal);

    for (int i = 0; i < nlocal; i++)
    {
        for (int j = 0; j < nlocal; j++)
        {
            Htmp(i, j) = h_mat.p[i * nlocal + j];
            Sinv(i, j) = s_mat.p[i * nlocal + j];
        }
    }
    int INFO = 0;

    int lwork = 3 * nlocal - 1; // tmp
    std::vector<std::complex<double>> work_vec(lwork);
    std::complex<double>* work = work_vec.data();

    std::vector<int> ipiv_vec(nlocal);
    int* IPIV = ipiv_vec.data();

    LapackConnector::zgetrf(nlocal, nlocal, Sinv, nlocal, IPIV, &INFO);
    LapackConnector::zgetri(nlocal, Sinv, nlocal, IPIV, work, lwork, &INFO);
    // I just use ModuleBase::ComplexMatrix temporarily, and will change it
    // to std::complex<double>*
    ModuleBase::ComplexMatrix dmk_base(nlocal, nlocal);
    for (int i = 0; i < nlocal; i++)
    {
        for (int j = 0; j < nlocal; j++)
        {
            dmk_base(i, j) = dmk[i * nlocal + j];
        }
    }
    const ModuleBase::ComplexMatrix x = Sinv * Htmp * dmk_base;
    edmk = form == EdmForm::Full ? x : 0.5 * (x + ModuleBase::transpose(x, true));
#endif

    ModuleBase::timer::end("TD_Efficiency", "edm_tddft");
    return;
} // edm_tddft

} // namespace module_dm
