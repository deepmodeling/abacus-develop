#ifdef __MPI
#include "ao_to_mo.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/tool_title.h"
#include "source_lcao/module_lr/utils/lr_util.h"
#include "source_lcao/module_lr/utils/lr_util_print.h"
namespace LR
{
    //output: col first, consistent with blas
    // coeff: nao*nbands in para2d, nbands*nao in psi  (row-para and constructed: nao)
    // X: nvirt*nocc in para2d, nocc*nvirt in psi (row-para and constructed: nvirt)
    template<>
    void ao_to_mo_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& mat_ao,
        const Parallel_Blkcyclic& pmat_ao,
        const psi::Psi<double>& coeff,
        const Parallel_Blkcyclic& pcoeff,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        const Parallel_Blkcyclic& pmat_mo,
        double* mat_mo,
        const bool add_on,
        const LR_Util::MO_TYPE type,
        const double factor)
    {
        ModuleBase::TITLE("LR", "ao_to_mo_pblas");
        assert(pmat_ao.comm() == pcoeff.comm() && pmat_ao.comm() == pmat_mo.comm());
        assert(pmat_ao.ictxt() == pcoeff.ictxt() && pmat_ao.ictxt() == pmat_mo.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        double empty_block(0);
        double* const mat_mo_data = mat_mo == nullptr ? &empty_block : mat_mo;

        const int nks = mat_ao.size();
        int nmo1_set, nmo2_set, imo1_set, imo2_set;
        LR_Util::set_dim(type, nocc, nvirt, nmo1_set, nmo2_set, imo1_set, imo2_set);
        const int nmo1 = nmo1_set;
        const int nmo2 = nmo2_set;
        const int imo1 = imo1_set + 1;
        const int imo2 = imo2_set + 1;
        const int i1 = 1;

        Parallel_Blkcyclic pVc;        // for intermediate Vc
        LR_Util::setup_2d_division(pVc, pmat_ao.nb(), naos, nmo1, pmat_ao.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            const int start = isk * pmat_mo.size();
            coeff.fix_k(isk);

            //Vc
            const ModuleBase::ddla_linalg::ResidentMatrix<double> ao(ddla, mat_ao[isk].data<double>(), pmat_ao.desc());
            const ModuleBase::ddla_linalg::ResidentMatrix<double> coefficients(ddla, coeff.get_pointer(), pcoeff.desc());
            ModuleBase::ddla_linalg::ResidentMatrix<double> vc(ddla, pVc.desc());
            double* const output = mat_mo_data + start;
            ModuleBase::ddla_linalg::ResidentMatrix<double> mo(ddla, output, pmat_mo.desc(), add_on);

            char transa = 'N';
            char transb = 'N';
            const double alpha = 1.0;
            const double beta = add_on ? 1.0 : 0.0;
            ModuleBase::ddla_linalg::gemm(transa, transb, naos, nmo1, naos, alpha, ao, i1, i1, coefficients, i1, imo1, beta, vc, i1, i1);

            transa = 'T';
            // mat_mo = c ^ TVc
            // descC puts M(nvirt) to row
            ModuleBase::ddla_linalg::gemm(transa, transb, nmo2, nmo1, naos, factor, coefficients, i1, imo2, vc, i1, i1, beta, mo, i1, i1);
            mo.copy_to_host(output);

        }
    }

    template<>
    void ao_to_mo_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& mat_ao,
        const Parallel_Blkcyclic& pmat_ao,
        const psi::Psi<std::complex<double>>& coeff,
        const Parallel_Blkcyclic& pcoeff,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        const Parallel_Blkcyclic& pmat_mo,
        std::complex<double>* const mat_mo,
        const bool add_on,
        const LR_Util::MO_TYPE type,
        const std::complex<double> factor)
    {
        ModuleBase::TITLE("LR", "ao_to_mo_pblas");
        assert(pmat_ao.comm() == pcoeff.comm() && pmat_ao.comm() == pmat_mo.comm());
        assert(pmat_ao.ictxt() == pcoeff.ictxt() && pmat_ao.ictxt() == pmat_mo.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        std::complex<double> empty_block(0);
        std::complex<double>* const mat_mo_data = mat_mo == nullptr ? &empty_block : mat_mo;

        const int nks = mat_ao.size();
        int nmo1_set, nmo2_set, imo1_set, imo2_set;
        LR_Util::set_dim(type, nocc, nvirt, nmo1_set, nmo2_set, imo1_set, imo2_set);
        const int nmo1 = nmo1_set;
        const int nmo2 = nmo2_set;
        const int imo1 = imo1_set + 1;
        const int imo2 = imo2_set + 1;
        const int i1 = 1;

        Parallel_Blkcyclic pVc;        // for intermediate Vc
        LR_Util::setup_2d_division(pVc, pmat_ao.nb(), naos, nmo1, pmat_ao.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            const int start = isk * pmat_mo.size();
            coeff.fix_k(isk);

            //Vc
            const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> ao(ddla, mat_ao[isk].data<std::complex<double>>(), pmat_ao.desc());
            const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> coefficients(ddla, coeff.get_pointer(), pcoeff.desc());
            ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> vc(ddla, pVc.desc());
            std::complex<double>* const output = mat_mo_data + start;
            ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> mo(ddla, output, pmat_mo.desc(), add_on);

            char transa = 'N';
            char transb = 'N';
            const std::complex<double> alpha(1.0, 0.0);
            const std::complex<double> beta = add_on ? std::complex<double>(1.0, 0.0) : std::complex<double>(0.0, 0.0);
            ModuleBase::ddla_linalg::gemm(transa, transb, naos, nmo1, naos, alpha, ao, i1, i1, coefficients, i1, imo1, beta, vc, i1, i1);

            transa = 'C';
            // mat_mo = c ^ TVc
            // descC puts M(nvirt) to row
            ModuleBase::ddla_linalg::gemm(transa, transb, nmo2, nmo1, naos, factor, coefficients, i1, imo2, vc, i1, i1, beta, mo, i1, i1);
            mo.copy_to_host(output);
        }
    }
}
#endif
