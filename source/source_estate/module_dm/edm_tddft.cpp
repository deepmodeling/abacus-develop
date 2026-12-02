#include "edm_tddft.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/timer.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/tool_title.h"

#include <cassert>
#include <vector>
#include "source_base/tool_quit.h"

namespace module_dm
{
void edm_tddft(const Parallel_Blkcyclic& layout,
               const ModuleBase::MatrixBlock<std::complex<double>>& h_mat,
               const ModuleBase::MatrixBlock<std::complex<double>>& s_mat,
               std::complex<double>* dmk,
               ModuleBase::ComplexMatrix& edmk)
{
    edm_tddft(layout, h_mat, s_mat, dmk, edmk, nullptr);
}

// use the original formula (Hamiltonian matrix) to calculate energy density matrix
void edm_tddft(const Parallel_Blkcyclic& layout,
               const ModuleBase::MatrixBlock<std::complex<double>>& h_mat,
               const ModuleBase::MatrixBlock<std::complex<double>>& s_mat,
               std::complex<double>* dmk,
               ModuleBase::ComplexMatrix& edmk,
               const ModuleBase::DdlaContext* ddla)
{
    ModuleBase::TITLE("elecstate", "edm_tddft");
    ModuleBase::timer::start("TD_Efficiency", "edm_tddft");

    // Scalapack getrf/getri/gemm/geadd below take the GLOBAL matrix
    // dimension; using a local row count would truncate the operations.
    const int nlocal = layout.nrglb();
    assert(nlocal >= 0);

#ifdef __MPI
        const int nloc = layout.size();
        const int ncol = layout.ncloc();
        const int nrow = layout.nrloc();

        edmk.create(ncol, nrow);
        std::vector<std::complex<double>> Htmp_vec(nloc);
        std::vector<std::complex<double>> Sinv_vec(nloc);
        std::vector<std::complex<double>> tmp1_vec(nloc);
        std::vector<std::complex<double>> tmp2_vec(nloc);
        std::vector<std::complex<double>> tmp3_vec(nloc);
        std::vector<std::complex<double>> tmp4_vec(nloc);
        std::complex<double>* Htmp = Htmp_vec.data();
        std::complex<double>* Sinv = Sinv_vec.data();
        std::complex<double>* tmp1 = tmp1_vec.data();
        std::complex<double>* tmp2 = tmp2_vec.data();
        std::complex<double>* tmp3 = tmp3_vec.data();
        std::complex<double>* tmp4 = tmp4_vec.data();

        // The buffers are value-initialized to zero by the std::vector
        // constructors and fully overwritten below (Htmp/Sinv by copy,
        // tmp1~tmp4 by gemm with beta == 0), so no explicit zeroing is needed.
        const int inc = 1;


        BlasConnector::copy(nloc, h_mat.p, inc, Htmp, inc);
        BlasConnector::copy(nloc, s_mat.p, inc, Sinv, inc);

        std::vector<int> ipiv(nloc, 0);
        int info = 0;
        const int one_int = 1;

        const char N_char = 'N';
        const char T_char = 'T';
        const std::complex<double> one_complex = {1.0, 0.0};
        const std::complex<double> zero_complex = {0.0, 0.0};
        const std::complex<double> half_complex = {0.5, 0.0};

        if (ddla != nullptr)
        {
            using ModuleBase::ddla_linalg::ResidentLU;
            using ModuleBase::ddla_linalg::ResidentMatrix;
            using Complex = std::complex<double>;
            const int* desc = layout.desc();
            const Complex* density_ptr = dmk;
            const ResidentMatrix<Complex> density(ddla, density_ptr, desc);
            // left: H(k), then S^{-1} H(k) in place (Htmp is a scratch copy)
            ResidentMatrix<Complex> left(ddla, Htmp, desc, true);
            ResidentMatrix<Complex> right(ddla, desc);
            ResidentMatrix<Complex> result(ddla, edmk.c, desc, false);
            {
            ResidentMatrix<Complex> overlap(ddla, Sinv, desc, true);
            const ResidentLU<Complex> factor(overlap);
                if (factor.info() != 0)
                {
                    ModuleBase::WARNING_QUIT("module_dm::edm_tddft", "LibDDLA pgetrf found a singular S(k)");
                }
                // right = H(k) S^{-1}
                ModuleBase::ddla_linalg::geadd('N', nlocal, nlocal, one_complex, left, zero_complex, right);
            factor.solve('R', nlocal, right);
            factor.solve('L', nlocal, left);
            }
            // result = 0.5 * (H S^{-1})^T * DM + 0.5 * DM * (S^{-1} H)^T
            ModuleBase::ddla_linalg::gemm('N', 'T', nlocal, nlocal, nlocal, one_complex, density, left, zero_complex, result);
            ModuleBase::ddla_linalg::gemm('T', 'N', nlocal, nlocal, nlocal, half_complex, right, density, half_complex, result);
            result.copy_to_host(edmk.c);
            ModuleBase::timer::end("TD_Efficiency", "edm_tddft");
            return;
        }
        else
        {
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

            lwork = work[0].real();
            work.resize(lwork, 0);
            liwork = iwork[0];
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

            // tmp1 = Htmp * Sinv
            ModuleBase::ddla_linalg::gemm(ddla,
                               N_char,
                               N_char,
                               nlocal,
                               nlocal,
                               nlocal,
                               one_complex,
                               Htmp,
                               layout.desc(),
                               Sinv,
                               layout.desc(),
                               zero_complex,
                               tmp1,
                               layout.desc());

            // tmp3 = Sinv * Htmp
            ModuleBase::ddla_linalg::gemm(ddla,
                               N_char,
                               N_char,
                               nlocal,
                               nlocal,
                               nlocal,
                               one_complex,
                               Sinv,
                               layout.desc(),
                               Htmp,
                               layout.desc(),
                               zero_complex,
                               tmp3,
                               layout.desc());
        }

        // tmp2 = tmp1^T * dmk
        ModuleBase::ddla_linalg::gemm(ddla,
                           T_char,
                           N_char,
                           nlocal,
                           nlocal,
                           nlocal,
                           one_complex,
                           tmp1,
                           layout.desc(),
                           dmk,
                           layout.desc(),
                           zero_complex,
                           tmp2,
                           layout.desc());

        // tmp4 = dmk * tmp3^T
        ModuleBase::ddla_linalg::gemm(ddla,
                           N_char,
                           T_char,
                           nlocal,
                           nlocal,
                           nlocal,
                           one_complex,
                           dmk,
                           layout.desc(),
                           tmp3,
                           layout.desc(),
                           zero_complex,
                           tmp4,
                           layout.desc());

        // tmp4 = 0.5 * (tmp2 + tmp4)
        ModuleBase::ddla_linalg::geadd(ddla,
                            N_char,
                            nlocal,
                            nlocal,
                            half_complex,
                            tmp2,
                            layout.desc(),
                            half_complex,
                            tmp4,
                            layout.desc());

        BlasConnector::copy(nloc, tmp4, inc, edmk.c, inc);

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
        ModuleBase::ComplexMatrix tmp_dmk_base(nlocal, nlocal);
        for (int i = 0; i < nlocal; i++)
        {
            for (int j = 0; j < nlocal; j++)
            {
                tmp_dmk_base(i, j) = dmk[i * nlocal + j];
            }
        }
        edmk = 0.5 * (Sinv * Htmp * tmp_dmk_base + tmp_dmk_base * Htmp * Sinv);
#endif

    ModuleBase::timer::end("TD_Efficiency", "edm_tddft");
    return;
} // edm_tddft

} // namespace module_dm
