#ifdef __MPI
#include "dm_trans.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/tool_title.h"
#include "source_lcao/module_lr/utils/lr_util.h"
namespace LR
{

    //output: col first, consistent with blas
    // c: nao*nbands in para2d, nbands*nao in psi  (row-para and constructed: nao)
    // X: nvirt*nocc in para2d, nocc*nvirt in psi (row-para and constructed: nvirt)
template <>
std::vector<container::Tensor> cal_dm_trans_pblas(const ModuleBase::DdlaContext* ddla,
    const double* const X_istate,
    const Parallel_Blkcyclic& px,
    const psi::Psi<double>& c,
    const Parallel_Blkcyclic& pc,
    const int naos,
    const int nocc,
    const int nvirt,
    const Parallel_Blkcyclic& pmat,
    const double factor,
    const LR_Util::MO_TYPE type)
{
    ModuleBase::TITLE("hamilt_lrtd", "cal_dm_trans_pblas");
    assert(px.comm() == pc.comm() && px.comm() == pmat.comm());
    assert(px.ictxt() == pc.ictxt() && px.ictxt() == pmat.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        double empty_block(0);
        const double* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;

    const int nks = c.get_nk();
    const int i1 = 1;
    int nmo1_set, nmo2_set, imo1_set, imo2_set;
    LR_Util::set_dim(type, nocc, nvirt, nmo1_set, nmo2_set, imo1_set, imo2_set);
    const int nmo1 = nmo1_set;
    const int nmo2 = nmo2_set;
    const int imo1 = imo1_set + 1;
    const int imo2 = imo2_set + 1;

    std::vector<container::Tensor> dm_trans(nks,
        container::Tensor(DAT::DT_DOUBLE, DEV::CpuDevice, { pmat.ncloc(), pmat.nrloc() }));
    for (int isk = 0; isk < nks; ++isk)
    {
        c.fix_k(isk);
        const int x_start = isk * px.size();

        char transa = 'N';
        char transb = 'T';
        const double alpha = 1.0;
        const double beta = 0;

        // 1. [X*C_occ^T]^T=C_occ*X^T
        Parallel_Blkcyclic pXc; // nvirt*naos
        LR_Util::setup_2d_division(pXc, px.nb(), naos, nmo2, px.ictxt());
        const ModuleBase::ddla_linalg::ResidentMatrix<double> coefficients(ddla, c.get_pointer(), pc.desc());
        const double* const x_input = X_istate_data + x_start;
        const ModuleBase::ddla_linalg::ResidentMatrix<double> x(ddla, x_input, px.desc());
        ModuleBase::ddla_linalg::ResidentMatrix<double> xc(ddla, pXc.desc());
        double* const output = dm_trans[isk].data<double>();
        ModuleBase::ddla_linalg::ResidentMatrix<double> dm(ddla, output, pmat.desc(), false);
        ModuleBase::ddla_linalg::gemm(transa, transb, naos, nmo2, nmo1, alpha, coefficients, 1, imo1, x, 1, 1, beta, xc, 1, 1);

        // 2. C_virt*[X*C_occ^T]
        ModuleBase::ddla_linalg::gemm(transa, transb, naos, naos, nmo2, factor, coefficients, 1, imo2, xc, 1, 1, beta, dm, 1, 1);
        dm.copy_to_host(output);
    }
    return dm_trans;
}
template <>
std::vector<container::Tensor> cal_dm_trans_pblas(const ModuleBase::DdlaContext* ddla,
    const std::complex<double>* const X_istate,
    const Parallel_Blkcyclic& px,
    const psi::Psi<std::complex<double>>& c,
    const Parallel_Blkcyclic& pc,
    const int naos,
    const int nocc,
    const int nvirt,
    const Parallel_Blkcyclic& pmat,
    const std::complex<double> factor,
    const LR_Util::MO_TYPE type)
{
    ModuleBase::TITLE("hamilt_lrtd", "cal_dm_trans_pblas");
    assert(px.comm() == pc.comm() && px.comm() == pmat.comm());
    assert(px.ictxt() == pc.ictxt() && px.ictxt() == pmat.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        std::complex<double> empty_block(0);
        const std::complex<double>* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;
    const int nks = c.get_nk();
    const int i1 = 1;
    int nmo1_set, nmo2_set, imo1_set, imo2_set;
    LR_Util::set_dim(type, nocc, nvirt, nmo1_set, nmo2_set, imo1_set, imo2_set);
    const int nmo1 = nmo1_set;
    const int nmo2 = nmo2_set;
    const int imo1 = imo1_set + 1;
    const int imo2 = imo2_set + 1;

    std::vector<container::Tensor> dm_trans(nks,
        container::Tensor(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, {pmat.ncloc(), pmat.nrloc()}));
    for (int isk = 0; isk < nks; ++isk)
    {
        c.fix_k(isk);
        const int x_start = isk * px.size();

        // ============== C_virt * X * C_occ^\dagger=============
        // char transa = 'N';
        // char transb = 'C';
        // // 1. [X*C_occ^\dagger]^\dagger=C_occ*X^\dagger
        // Parallel_Blkcyclic pXc;
        // LR_Util::setup_2d_division(pXc, px.nb(), naos, nvirt,px.blacs_ctxt);
        // container::Tensor Xc(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { pXc.ncloc(), pXc.nrloc()
        // });//row is "inside"(memory contiguity) for pblas Xc.zero(); const std::complex<double> alpha(1.0, 0.0);
        // const std::complex<double> beta(0.0, 0.0);
        // pzgemm_(&transa, &transb, &naos, &nvirt, &nocc,
        //     &alpha, c.get_pointer(), &i1, &i1, pc.desc,
        //     X_istate_data + x_start, &i1, &i1, px.desc,
        //     &beta, Xc.data<std::complex<double>>(), &i1, &i1, pXc.desc);

        // // 2. C_virt*[X*C_occ^\dagger]
        // pzgemm_(&transa, &transb, &naos, &naos, &nvirt,
        //     &alpha, c.get_pointer(), &i1, &ivirt, pc.desc,
        //     Xc.data<std::complex<double>>(), &i1, &i1, pXc.desc,
        //     &beta, dm_trans[isk].data<std::complex<double>>(), &i1, &i1, pmat.desc);

        // ============== [C_virt * X * C_occ^\dagger]^T=============
        // ============== = [C_occ^* * X^T * C_virt^T]=============
        // 1. X*C_occ^\dagger
        char transa = 'N';
        char transb = 'C';
        Parallel_Blkcyclic pXc;
        LR_Util::setup_2d_division(pXc, px.nb(), nmo2, naos, px.ictxt());
        const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> coefficients(ddla, c.get_pointer(), pc.desc());
        const std::complex<double>* const x_input = X_istate_data + x_start;
        const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> x(ddla, x_input, px.desc());
        ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> xc(ddla, pXc.desc());
        std::complex<double>* const output = dm_trans[isk].data<std::complex<double>>();
        ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> dm(ddla, output, pmat.desc(), false);
        const std::complex<double> alpha(1.0, 0.0);
        const std::complex<double> beta(0.0, 0.0);
        ModuleBase::ddla_linalg::gemm(transa, transb, nmo2, naos, nmo1, alpha, x, i1, i1, coefficients, i1, imo1, beta, xc, i1, i1);

        // 2. [X*C_occ^\dagger]^TC_virt^T
        transa = transb = 'T';
        ModuleBase::ddla_linalg::gemm(transa, transb, naos, naos, nmo2, factor, xc, i1, i1, coefficients, i1, imo2, beta, dm, i1, i1);
        dm.copy_to_host(output);
    }
    return dm_trans;
}
}
#endif
